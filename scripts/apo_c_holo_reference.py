"""Resolve and independently read back an Apo pair's sealed Holo reference."""

import json
from functools import lru_cache
from pathlib import Path

import gemmi

from apo_c_pair import revision
from apo_c_pilot import open_catalog, read_json, sha
from holo_source_mapping import MappingError, assembly_instances
from holo_v1_export import describe_instances, export, output_label


class HoloReferenceFileError(ValueError):
    """A pinned Holo reference must be restored before this pair can publish."""

    def __init__(self, path, expected_sha256, reason):
        self.path = str(path)
        self.expected_sha256 = expected_sha256
        self.reason = reason
        super().__init__(f'{reason}: {path}')


def check_reference_file(path, expected_sha256):
    try:
        actual = sha(Path(path))
    except FileNotFoundError as error:
        raise HoloReferenceFileError(path, expected_sha256, 'HOLO_REFERENCE_MISSING') from error
    if actual != expected_sha256:
        raise HoloReferenceFileError(path, expected_sha256, 'HOLO_REFERENCE_SHA256_MISMATCH')


def read_holo_context(original, identity):
    """Read the first source model and its complete Assembly copies into memory."""
    source = Path(original)
    check_reference_file(source, identity['source_sha256'])
    block = gemmi.cif.read(str(source)).sole_block()
    if revision(block, identity['pdb_id'])[0] != identity['revision']:
        raise ValueError('Holo original revision differs from the fixed source')
    structure = gemmi.make_structure_from_block(block)
    if not structure or identity['model_scope'] != [structure[0].num]:
        raise ValueError('Holo observation does not use the first deposited model')
    copies = assembly_instances(structure, identity['assembly'], structure[0], include_water=True)
    counts = {key: sum(len(residue) for _, residue in residues)
              for key, (_, _, residues) in copies.items()}
    assembly = next(a for a in structure.assemblies if a.name == identity['assembly'])
    model = gemmi.make_assembly(assembly, structure[0], gemmi.HowToNameCopiedChain.AddNumber)
    if not counts or model.count_atom_sites() != sum(counts.values()):
        raise ValueError('Holo Assembly operators do not reproduce the source member counts')
    context = dict(assembly=identity['assembly'], source_model=structure[0].num,
                   altloc_scope=identity['altloc_scope'], atoms=model.count_atom_sites(),
                   instance_atom_counts=counts)
    return block, structure, model, context


def _inspect(reference):
    identity = reference['holo_identity']
    block, structure, _, context = read_holo_context(reference['holo_original'], identity)
    system = reference['holo_system']
    locator = reference['holo_source_mapping']
    mapping_path = Path(locator['path'])
    check_reference_file(mapping_path, locator['sha256'])
    mapping = read_json(mapping_path)
    artifact = mapping['artifact']
    if (any(mapping[k] != identity[k] for k in ('pdb_id', 'revision', 'source_sha256', 'assembly'))
            or mapping['source_model'] != context['source_model']
            or artifact['model_ids'] != identity['model_scope']
            or artifact['altloc_policy'] != identity['altloc_scope']
            or artifact['sha256'] != system['sha256']
            or sorted(mapping['partner_member_identities']) != sorted(identity['target_residue_instances'])):
        raise ValueError('sealed Holo source mapping differs from the pair identity')
    selected = mapping['instances']
    binding = sorted([key, selected[key]['label_asym'], selected[key]['operator']]
                     for key in mapping['binding_protein_instances'])
    if binding != sorted(identity['binding_instances']):
        raise ValueError('sealed Holo binding copies differ from the pair identity')
    instances, expanded = describe_instances(structure, identity['assembly'], structure[0])
    lineage_keys = ('entity', 'label_asym', 'operator', 'auth_asym', 'matrix', 'vector', 'output_label_asym')
    if (not set(selected) <= set(instances)
            or any(any(value.get(k) != instances[key].get(k) for k in lineage_keys)
                   for key, value in selected.items())):
        raise ValueError('sealed Holo Assembly copy lineage differs from the fixed source')
    labels = {output_label(v) for v in selected.values()}
    full_labels = {output_label(v) for v in instances.values()}
    args = (block, identity['pdb_id'], identity['assembly'], identity['model_scope'])
    options = dict(verify=True, expanded=instances if expanded else None)
    check_reference_file(system['path'], system['sha256'])
    try:
        observed, _ = export(Path(system['path']), *args, labels,
                             **({"verify_system_roundoff": True} if expanded else {}), **options)
    except (ValueError, MappingError) as error:
        raise HoloReferenceFileError(system['path'], system['sha256'],
                                     'HOLO_SYSTEM_READBACK_MISMATCH') from error
    if rounding := observed.get("coordinate_serialization_readback"):
        context["system_coordinate_serialization_readback"] = rounding
    if (observed['sha256'] != system['sha256'] or observed['atom_count'] != artifact['atom_count']
            or observed['model_members'][context['source_model']] != artifact['model_members'][str(context['source_model'])]):
        raise ValueError('sealed Holo system readback differs from the indexed asset')
    scope = ('complete_assembly' if labels == full_labels and observed['atom_count'] == context['atoms']
             else 'system')
    whole = reference.get('holo_assembly')
    if whole is not None:
        if whole['path'] == system['path']:
            if scope != 'complete_assembly' or whole['qc']['sha256'] != system['sha256']:
                raise ValueError('Holo system does not cover the referenced complete Assembly')
        else:
            check_reference_file(whole['path'], whole['qc']['sha256'])
            try:
                full, _ = export(Path(whole['path']), *args, full_labels, complete=True,
                                 **({"verify_assembly_roundoff": True} if expanded else {}), **options)
            except (ValueError, MappingError) as error:
                raise HoloReferenceFileError(whole['path'], whole['qc']['sha256'],
                                             'HOLO_COMPLETE_ASSEMBLY_READBACK_MISMATCH') from error
            if full['sha256'] != whole['qc']['sha256'] or full['atom_count'] != context['atoms']:
                raise HoloReferenceFileError(whole['path'], whole['qc']['sha256'],
                                             'HOLO_COMPLETE_ASSEMBLY_READBACK_MISMATCH')
    if whole is not None and whole['path'] != system['path']:
        if rounding := full.get('coordinate_serialization_readback'):
            context['assembly_coordinate_serialization_readback'] = rounding
    return scope, context, observed['atom_count']


def reference_signatures(reference):
    identity = reference["holo_identity"]
    files = [(reference["holo_original"], identity["source_sha256"])]
    for name in ("holo_system", "holo_source_mapping"):
        asset = reference[name]
        files.append((asset["path"], asset["sha256"]))
    if whole := reference["holo_assembly"]:
        files.append((whole["path"], whole["qc"]["sha256"]))
    stamps = []
    for path, checksum in dict.fromkeys(files):
        # Filesystems can report the same stat timestamp for two writes. Validate
        # the bytes even on a warm hit before reusing the costly semantic audit.
        check_reference_file(path, checksum)
        try:
            info = Path(path).stat()
        except FileNotFoundError as error:
            raise HoloReferenceFileError(path, checksum, "HOLO_REFERENCE_MISSING") from error
        stamps.append((path, checksum, info.st_dev, info.st_ino, info.st_size,
                       info.st_mtime_ns, info.st_ctime_ns))
    return tuple(stamps)


@lru_cache(maxsize=64)
def _verified_inspection(reference_json, stamps):
    # The cache lives in one worker. Cold or changed files still undergo full readback.
    return _inspect(json.loads(reference_json))


def resolve_holo_reference(catalog, case, holo):
    with open_catalog(Path(catalog)) as db:
        row = db.execute("SELECT error_message FROM run_item WHERE object_id=? AND stage='STRUCTURE_OBSERVATION' "
                         "AND output_uri IS NOT NULL ORDER BY updated_at DESC,run_id DESC LIMIT 1",
                         (case['id'],)).fetchone()
    if row is None:
        raise ValueError('Holo System ID is absent from the sealed catalog')
    record = json.loads(row[0])
    identity = case['identity']
    if record['identity'] != identity or not all(
        record['qc'].get(k) == 'PASS' for k in
        ('coordinate_identity', 'experimental_fidelity', 'topology', 'partner_scope_qc')
    ):
        raise ValueError('sealed Holo identity or structure QC differs')
    files = record['files']
    system = files['system_cif']
    if system['path'] != case['system_uri'] or files['source_mmcif']['sha256'] != identity['source_sha256']:
        raise ValueError('sealed Holo file record differs from the prepared case')
    reference = dict(holo_system=system.copy(), holo_source_mapping=files['source_mapping'],
                     holo_identity=identity, holo_original=holo['source'], holo_assembly=None)
    whole = files.get('complete_assembly')
    if whole and whole.get('readback') == 'PASS' and whole.get('model_scope') == identity['model_scope']:
        reference['holo_assembly'] = {'path': whole['path'], 'qc': {'sha256': whole['sha256']}}
    stamps = reference_signatures(reference)
    scope, context, atoms = _verified_inspection(json.dumps(reference, sort_keys=True), stamps)
    current = reference_signatures(reference)
    if stamps != current:
        path, checksum, *_ = next(after for before, after in zip(stamps, current, strict=True)
                                  if before != after)
        raise HoloReferenceFileError(path, checksum, "HOLO_REFERENCE_CHANGED_DURING_READBACK")
    reference['holo_context'] = json.loads(json.dumps(context))
    reference['holo_system']['scope'] = scope
    if scope == 'complete_assembly' and reference['holo_assembly'] is None:
        reference['holo_assembly'] = {'path': system['path'], 'qc': {'sha256': system['sha256']}}
    return reference, _audit(reference, atoms)


def _audit(reference, atoms):
    context = reference['holo_context']
    return dict(path=reference['holo_system']['path'], scope=reference['holo_system']['scope'],
                fixed_original=reference['holo_original'], assembly=context['assembly'],
                model=context['source_model'], atoms=atoms, context_atoms=context['atoms'],
                source_identity_revision_and_hash_ok=True, output_model_matches=True,
                atom_ids_and_altloc_ok=True, coordinates_ok=True, occupancy_ok=True,
                applicable_connection_endpoints_ok=True, hash_ok=True)


def audit_holo_reference(reference):
    scope, context, atoms = _inspect(reference)
    if reference['holo_system']['scope'] != scope or reference['holo_context'] != context:
        raise ValueError('recorded Holo scope differs from the fixed source and sealed asset')
    return _audit(reference, atoms)
