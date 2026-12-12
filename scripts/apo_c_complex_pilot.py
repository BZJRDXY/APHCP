"""Replay fixed complex Apo candidates while retaining each Assembly and model observation."""

import argparse
from collections import Counter, defaultdict
from itertools import islice, product
from pathlib import Path
from typing import NamedTuple

import gemmi
import numpy as np
from scipy.spatial import cKDTree

from apo_c_chain_equivalence import assignment_evidence, symmetry_geometry, symmetry_proof
from apo_c_discovery_routes import composite_source_taxa, organism_id, polymer_sequence
from apo_c_pair import atom_pos, ca, exact_construct_containment, get_sequence, reference_positions, revision, sequence_map
from apo_c_pilot import now, read_json, sha, write_json
from apo_c_site_run import digest
from apo_c_triplet_regression import connections_for_target, contact_candidates, positive_heavy, residue_index, target_members
from apo_c_target_scope import fixed_target_scope
from apo_c_union_triage import accessions
from holo_source_mapping import assembly_instances


def open_original(path, expected_pdb, expected_revision, expected_hash):
    path = Path(path)
    if sha(path) != expected_hash:
        raise ValueError('original checksum differs')
    block = gemmi.cif.read(str(path)).sole_block()
    observed, _ = revision(block, expected_pdb)
    if observed != expected_revision:
        raise ValueError('original revision differs')
    structure = gemmi.make_structure_from_block(block)
    models = {m.num: m for m in structure}
    if not models or len(models) != len(structure):
        raise ValueError('empty or ambiguous deposited model inventory')
    return block, structure, models


class DepositedChain(NamedTuple):
    accession: str | None
    sequence: tuple
    monomers: tuple
    reference: dict
    entity: str
    author: str
    taxon: str | None
    accessions: tuple
    reference_by_accession: dict | None = None
    composite_taxa: tuple = ()


def chain_key(block, structure, label, rows, *, allow_aligned_register=False):
    """Describe the actual deposited polymer even if its UniProt namespace is absent."""
    polymers = [(author, residue) for author, residue in rows
                if residue.entity_type == gemmi.EntityType.Polymer]
    entities = {str(r.entity_id) for _,r in polymers}
    authors = {author for author,_ in polymers}
    if len(entities)!=1 or len(authors)!=1 or any(r.subchain!=label for _,r in polymers):
        return None
    entity,author=entities.pop(),authors.pop()
    ids=tuple(sorted(accessions(block,entity)))
    record=structure.get_entity(entity)
    declared=polymer_sequence(block,entity)
    if not record or not record.full_sequence or not declared or tuple(record.full_sequence)!=declared:
        return None
    sequence=tuple(get_sequence(structure,polymers))
    if not sequence or ("X" in sequence and not allow_aligned_register):
        return None
    if any(r.label_seq and (not 1<=r.label_seq<=len(declared) or declared[r.label_seq-1]!=r.name)
           for _,r in polymers):
        return None
    accession=ids[0] if len(ids)==1 else None
    ref=reference_positions(block,accession,author) if accession else {}
    multi = ({name: reference_positions(block, name, author) for name in ids}
             if allow_aligned_register and len(ids) > 1 else None)
    return DepositedChain(accession, sequence, declared, ref, entity, author, organism_id(block, entity),
                          ids, multi, composite_source_taxa(block, entity))


MULTI_ACCESSION_EXACT = "EXACT_DEPOSITED_CONSTRUCT_AND_MULTI_ACCESSION_REGISTER"
COMPOSITE_SOURCE_EXACT = "EXACT_DEPOSITED_CONSTRUCT_AND_COMPOSITE_SOURCE"


def anchored_multi_accession(chain, site_positions):
    """The same single deposited reference must cover every required position."""
    tables = chain.reference_by_accession or {}
    wanted = set(site_positions)
    covering = [(name, table) for name, table in tables.items() if wanted and wanted <= table.keys()]
    if len(covering) != 1:
        return None
    name, table = covering[0]
    if any(wanted & other.keys() for key, other in tables.items() if key != name):
        return None
    return name, table


def chain_alignment_evidence(holo, candidate, site_positions, *, allow_aligned_register=False):
    if holo is None or candidate is None:
        return None,"DEPOSITED_ENTITY_OR_MONOMER_SCOPE_UNRESOLVED"
    same_accession = bool(holo.accession and holo.accession==candidate.accession)
    # Never use an unknown one-letter monomer to establish exact containment.
    span=(exact_construct_containment(holo.sequence,candidate.sequence,site_positions)
          if "X" not in holo.sequence and "X" not in candidate.sequence else None)
    if span is not None:
        left,right,n=span
        if holo.monomers[left-1:left+n-1]==candidate.monomers[right-1:right+n-1]:
            if same_accession:
                return {left+i:right+i for i in range(n)},"SHARED_DEPOSITED_ACCESSION"
            if (allow_aligned_register and left == right == 1 and n >= 40
                    and len(holo.monomers) == len(candidate.monomers) == n
                    and holo.reference_by_accession and candidate.reference_by_accession
                    and all(holo.reference_by_accession.values())
                    and holo.reference_by_accession == candidate.reference_by_accession
                    and (not holo.taxon or not candidate.taxon or holo.taxon == candidate.taxon)
                    and anchored_multi_accession(holo, site_positions)):
                return dict(zip(range(1, n+1), range(1, n+1))), MULTI_ACCESSION_EXACT
            if (allow_aligned_register and left == right == 1 and n >= 40
                    and len(holo.monomers) == len(candidate.monomers) == n
                    and len(set(holo.sequence)) >= 5
                    and holo.composite_taxa and holo.composite_taxa == candidate.composite_taxa
                    and holo.accessions == candidate.accessions):
                return {i: i for i in range(1, n + 1)}, COMPOSITE_SOURCE_EXACT
            # A simple source without reference IDs still requires the full fixed construct and taxon.
            if not holo.taxon or holo.taxon!=candidate.taxon:
                return None,"EXACT_CONSTRUCT_WITH_UNRESOLVED_OR_DIFFERENT_TAXON"
            if not (len(holo.monomers)==len(candidate.monomers)==n and holo.monomers==candidate.monomers
                    and n>=40 and len(set(holo.sequence))>=5):
                return None,"NO_SHARED_ACCESSION_AND_FULL_CONSTRUCT_NOT_EXACT"
            return {left+i:right+i for i in range(n)},"EXACT_DEPOSITED_MONOMERS_AND_TAXON"
    if not same_accession:
        return None,"NO_SHARED_ACCESSION_OR_EXACT_TAXON_CONSTRUCT"
    mapped, basis = shared_reference_register(holo, candidate, site_positions)
    if mapped is not None or not allow_aligned_register:
        return mapped, basis
    return aligned_deposited_register(holo, candidate, site_positions)


def shared_reference_register(holo, candidate, site_positions):
    if not holo.reference or not candidate.reference:
        return None,"NO_COMPARABLE_DEPOSITED_REFERENCE_REGISTER"
    reverse={ref:pos for pos,ref in candidate.reference.items()}
    if len(reverse)!=len(candidate.reference):
        return None,"CANDIDATE_REGISTER_NOT_UNIQUE"
    mapped={p:reverse[u] for p,u in holo.reference.items()
            if u in reverse and 0<p<=len(holo.monomers) and 0<reverse[u]<=len(candidate.monomers)}
    if (not set(site_positions)<=mapped.keys() or len(mapped)<.85*min(len(holo.monomers),len(candidate.monomers))
            or any(holo.monomers[p-1]!=candidate.monomers[mapped[p]-1] for p in site_positions)
            or sum(holo.monomers[p-1]==candidate.monomers[q-1] for p,q in mapped.items())<.95*len(mapped)):
        return None,"DEPOSITED_REGISTER_SITE_OR_CONSTRUCT_COVERAGE_INSUFFICIENT"
    return mapped,"SHARED_ACCESSION_OBSERVED_REGISTER"


ALIGNED_REGISTER = "SHARED_ACCESSION_TAXON_AND_STABLE_DEPOSITED_ALIGNMENT"


def aligned_deposited_register(holo, candidate, site_positions):
    if not holo.taxon or holo.taxon != candidate.taxon:
        return None, "ALIGNED_REGISTER_TAXON_UNRESOLVED_OR_DIFFERENT"
    left, right = holo.monomers, candidate.monomers
    mapping, stats = sequence_map(left, right)
    if min(stats["query_coverage"], stats["candidate_coverage"]) < .90 or stats["identity_on_aligned_positions"] < .99:
        return None, "ALIGNED_REGISTER_CONSTRUCT_COVERAGE_OR_IDENTITY_INSUFFICIENT"
    if (not site_positions or not set(site_positions) <= mapping.keys()
            or any(left[i-1] != right[mapping[i]-1] or "X" in (holo.sequence[i-1], candidate.sequence[mapping[i]-1])
                   for i in site_positions)):
        return None, "ALIGNED_REGISTER_SITE_MONOMER_UNRESOLVED_OR_DIFFERENT"
    if any(holo.reference[i] != candidate.reference[j] for i, j in mapping.items()
           if i in holo.reference and j in candidate.reference):
        return None, "ALIGNED_REGISTER_CONFLICTS_WITH_DEPOSITED_NUMBERING"
    reverse, _ = sequence_map(right, left)
    opposite, _ = sequence_map(left[::-1], right[::-1])
    if (mapping != {i:j for j,i in reverse.items()}
            or mapping != {len(left)+1-i:len(right)+1-j for i,j in opposite.items()}):
        return None, "ALIGNED_REGISTER_DEPENDS_ON_ALIGNMENT_DIRECTION"
    return mapping, ALIGNED_REGISTER


def deposited_copy_alignment(holo, candidate, site_positions):
    return chain_alignment_evidence(holo,candidate,site_positions)[0]



def injective_assignments(choices, compatible=None):
    """Generate assignments in a stable order, pruning reused chain copies early."""
    keys = sorted(choices, key=lambda key: (len(choices[key]), key))

    def assign(depth, mapped, used):
        if depth == len(keys):
            yield tuple(sorted(mapped))
            return
        key = keys[depth]
        for copy in choices[key]:
            if copy not in used and (compatible is None or all(compatible(h, c, key, copy) for h,c in mapped)):
                yield from assign(depth + 1, (*mapped, (key, copy)), used | {copy})

    yield from assign(0, (), set())


def holo_view(block, structure, model, identity, *, allow_aligned_register=False, target_ccd=None):
    units = assembly_instances(structure, str(identity['assembly']), model, include_water=True)
    bound = [str(x[0]) for x in identity['binding_instances']]
    if not bound or len(bound) != len(set(bound)):
        raise ValueError('missing or repeated required receptor copy')
    for copy, label, operator in identity['binding_instances']:
        if copy not in units or units[copy][1] != label or str(units[copy][0].name) != str(operator):
            raise ValueError(f'required receptor is absent or differs in model {model.num}: {copy}')
    target_rows = identity['target_residue_instances']
    if not target_rows or len({tuple(row) for row in target_rows}) != len(target_rows):
        raise ValueError('missing or repeated target members')
    for copy, label, operator, *_ in target_rows:
        if copy not in units or units[copy][1] != label or str(units[copy][0].name) != str(operator):
            raise ValueError(f'target member copy is absent or differs in model {model.num}: {copy}')
    members, points, scope = fixed_target_scope(block, units, identity, target_ccd=target_ccd)
    keys = {key: chain_key(block, structure, units[key][1], units[key][2],
                            allow_aligned_register=allow_aligned_register) for key in bound}
    tree = cKDTree(points)
    footprint = set()
    altlocs = False
    for key in bound:
        op, _, rows = units[key]
        for number, (_, res) in residue_index(rows).items():
            aa = positive_heavy(res, op)
            if aa and float(min(tree.query([a['xyz'] for a in aa])[0])) <= 4:
                footprint.add((key, number))
                altlocs |= any(a['altloc'] for a in aa)
    if {k for k, n in footprint} != set(bound):
        raise ValueError('some required receptor copies have no observable contact site in this model')
    reasons = []
    reasons.extend(sorted({x['reason'] for x in scope['issues']}))
    if altlocs or any(a['altloc'] for m in members for a in m['observed_heavy_atoms']):
        reasons.append('HOLO_TARGET_OR_SITE_ALTERNATIVES')
    links = scope['deposited_connections']
    target_ids = {(str(row[0]), str(row[4]), str(row[5]), str(row[6])) for row in target_rows}
    if any(
        min(tree.query([a['xyz'] for a in aa])[0]) <= 4
        for key, (op, _, rows) in units.items() if key not in bound
        for author, res in rows if res.entity_type == gemmi.EntityType.Polymer
        if (key, author, str(res.seqid), res.name) not in target_ids
        if (aa := positive_heavy(res, op))
    ):
        reasons.append('ADDITIONAL_POLYMER_COPY_CONTACTS_HOLO_TARGET')
    return units, keys, members, points, links, footprint, reasons, scope


def unobserved_contacts(instances, assignment, site_atoms, projections):
    """Keep modeled zero-occupancy atoms as uncertainty around the site."""
    site = cKDTree(list(site_atoms.values()))
    probes = [cKDTree(points) for points in projections]
    selected = {copy for _, copy in assignment}
    contacts = []
    for copy, (op, _, rows) in instances.items():
        for author, res in rows:
            if res.is_water() or (copy in selected and res.entity_type == gemmi.EntityType.Polymer):
                continue
            atoms = [atom_pos(atom, op) for atom in res if atom.occ <= 0 and not atom.element.is_hydrogen]
            if atoms and (min(site.query(atoms)[0]) <= 4 or any(min(p.query(atoms)[0]) <= 2 for p in probes)):
                contacts.append([copy, author, str(res.seqid), res.name])
    return contacts


def joint_geometry_constraint(hi, ci, identities, footprint, mapping):
    """Use an inter-chain distance lower bound before enumerating joint fits."""
    sites = {key: sorted(n for h,n in footprint if h == key) for key in identities}
    hr = {k: residue_index(hi[k][2]) for k in sites}
    cr = {k: residue_index(v[2]) for k,v in ci.items()}
    anchors = {}
    for h,c in mapping:
        chosen = (sites[h][0], sites[h][-1])
        rows = []
        for n in set(chosen):
            actual = mapping[h,c].get(n)
            if n in hr[h] and actual in cr[c]:
                hp, cp = ca(hr[h][n][1], hi[h][0]), ca(cr[c][actual][1], ci[c][0])
                if hp is not None and cp is not None:
                    rows.append((np.array(hp), np.array(cp)))
        anchors[h,c] = rows

    def compatible(h, c, other, counterpart):
        # A single rigid pose cannot move an inter-anchor distance by more than
        # the two point residuals combined. Keep sparse or missing probes for review.
        return all(abs(np.linalg.norm(x-z)-np.linalg.norm(y-t)) <= 5.0
                   for x,y in anchors[h,c] for z,t in anchors[other,counterpart])
    return compatible

def inspect_observation(holo_data, holo_structure, cb, cs, model, assembly, max_assignments, *,
                        allow_aligned_register=False, measure_bounded_prefix=False, check_deadline=None,
                        copies=None):
    hi, identities, _, ligand, _, footprint, _ = holo_data[:7]
    ci = copies if copies is not None else assembly_instances(cs, assembly, model, include_water=True)
    # Within this model every operator image shares its source rows, but not its placement.
    source_keys = {}
    candidate_keys = {}
    for key, (_, label, rows) in ci.items():
        source = (label, id(rows))
        if source not in source_keys:
            source_keys[source] = chain_key(cb, cs, label, rows, allow_aligned_register=allow_aligned_register)
        candidate_keys[key] = source_keys[source]
    choices = {key: [] for key in identities}
    sequence_mappings = {}
    identity_basis = {}
    identity_gaps = Counter()
    options = {"allow_aligned_register": True} if allow_aligned_register else {}
    for hkey, identity in identities.items():
        positions = {n for key, n in footprint if key == hkey}
        alignments = {}
        for ckey, candidate in candidate_keys.items():
            if id(candidate) not in alignments:
                alignments[id(candidate)] = chain_alignment_evidence(identity, candidate, positions, **options)
            mapping, basis = alignments[id(candidate)]
            if mapping is not None:
                sequence_mappings[hkey, ckey] = mapping
                identity_basis[hkey,ckey]=basis
                choices[hkey].append(ckey)
            else:
                identity_gaps[basis]+=1
        choices[hkey].sort()
    identity_report={"copy_options":choices,"identity_gaps":dict(identity_gaps),
        "unpaired_required_copies":[key for key in choices if not choices[key]]}
    if any(identity is None for identity in identities.values()):
        return {"status":"HOLO_CHAIN_IDENTITY_NEEDS_REVIEW",**identity_report}
    compatible = joint_geometry_constraint(hi, ci, identities, footprint, sequence_mappings)
    assignments = list(islice(injective_assignments(choices, compatible), max_assignments + 1))
    truncated = len(assignments) > max_assignments
    if truncated:
        if not measure_bounded_prefix:
            return {"status": "ASSIGNMENT_BUDGET_EXHAUSTED", "assignment_limit": max_assignments, **identity_report}
        assignments = assignments[:max_assignments]
    if not assignments:
        return {"status":"NO_JOINT_DEPOSITED_CHAIN_ASSIGNMENT",
                "assignment_gate":"REQUIRED_SIDE_WITH_NO_DEPOSITED_MATCH" if identity_report["unpaired_required_copies"]
                else "INJECTIVE_ASSIGNMENT_OR_INTERCHAIN_GEOMETRY",**identity_report}
    measured = []
    # The prefilter only removes distant water/polymer residues. All remaining
    # distances, alternative states and chain copies are evaluated per assignment.
    contact_index = contact_candidates(ci, check_deadline) if len(assignments) > 1 else None
    for assignment in assignments:
        if check_deadline is not None:
            check_deadline()
        try:
            row = assignment_evidence(assignment, holo_structure, cs, cb, hi, ci, ligand,
                                      candidate_model_num=model.num, sequence_mappings=sequence_mappings,
                                      local_probe=True, contact_index=contact_index, footprint=footprint)
        except ValueError as error:
            measured.append({'assignment': assignment, 'measurement_gap': str(error)})
            continue
        site = row['site_residues']
        if {(x['holo_instance'], x['holo_label_seq']) for x in site} != footprint:
            raise ValueError('joint measurement did not preserve the observed Holo footprint')
        row['site_residues_with_missing_or_different_atoms'] = [
            [x['holo_instance'], x['holo_label_seq']] for x in site
            if not x.get('candidate_has_CA') or x.get('missing_relative_holo_heavy_atoms')
            or x['holo_component'] != x.get('candidate_component')]
        row['candidate_site_alternatives'] = any(key[-1] for key in row['_site_atoms'])
        row['joint_chain_register'] = [
            {'holo_copy': h, 'candidate_copy': c, 'accession': (
                 anchored_multi_accession(identities[h], {i for key, i in footprint if key == h})[0]
                 if identity_basis[h,c] == MULTI_ACCESSION_EXACT else identities[h][0]),
             'mapped_construct_positions': len(sequence_mappings[h, c]),
             'holo_construct_positions': len(identities[h][2]),
             'candidate_construct_positions': len(candidate_keys[c][2]),
             'holo_monomers':identities[h][2],
             'candidate_monomers':candidate_keys[c][2],
             'identity_evidence':identity_basis[h,c],
             **({'register_sha256':digest(sequence_mappings[h,c])}
                if identity_basis[h,c] in (ALIGNED_REGISTER, MULTI_ACCESSION_EXACT) else {}),
             'holo_entity':identities[h].entity,'candidate_entity':candidate_keys[c].entity,
             'holo_taxon':identities[h].taxon,'candidate_taxon':candidate_keys[c].taxon,
             **({'source_taxa': list(identities[h].composite_taxa)}
                if identity_basis[h, c] == COMPOSITE_SOURCE_EXACT else {}),
             'construct_scope': ('EXACT' if identities[h][2] == candidate_keys[c][2]
                                 else 'TERMINAL_DIFFERENCE_NEEDS_REVIEW')}
            for h, c in assignment
        ]
        row['nearby_nonwater_review'] = [
            x for x in row['actual_components']['nonwater']
            if x['min_distance_to_mapped_site_atoms_A'] <= 4
            or x.get('min_distance_to_globally_projected_observed_holo_target_A', float('inf')) <= 2
            or x.get('min_distance_to_locally_projected_observed_holo_target_A', float('inf')) <= 2
        ]
        row['zero_occupancy_nearby_review'] = unobserved_contacts(
            ci, assignment, row['_site_atoms'],
            (row['_projected_target'], row['_locally_projected_target']))
        if row['site_residues_with_missing_or_different_atoms']:
            row['mapped_site_observation'] = 'INCOMPLETE'
        elif row['candidate_site_alternatives'] or row['zero_occupancy_nearby_review']:
            row['mapped_site_observation'] = 'CONFORMER_OR_OBSERVATION_NEEDS_REVIEW'
        elif row['nearby_nonwater_review']:
            row['mapped_site_observation'] = 'NEAR_NONWATER_NEEDS_REVIEW'
        else:
            row['mapped_site_observation'] = 'NO_MEASURED_NEAR_NONWATER'
        measured.append(row)

    equivalence = []
    classes = []
    geometry = None
    for i, observation in enumerate(measured):
        group = None
        if 'measurement_gap' not in observation:
            for candidates in classes:
                representative = measured[candidates[0]]
                if 'measurement_gap' in representative:
                    continue
                if check_deadline is not None:
                    check_deadline()
                if geometry is None:
                    geometry = symmetry_geometry(ci)
                try:
                    proof = symmetry_proof(ci, assignments[candidates[0]], assignments[i], representative, observation,
                                           geometry=geometry, check_deadline=check_deadline, require_equivalent=True)
                except (ValueError, np.linalg.LinAlgError):
                    continue
                if (representative['site_residues_with_missing_or_different_atoms']
                        == observation['site_residues_with_missing_or_different_atoms']
                        and proof['assembly_atom_max_error_A'] < .001
                        and proof['mapped_site_atom_max_error_A'] < .001
                        and proof['observed_holo_target_probe_max_error_A'] < .001
                        and proof['nearby_component_identity_and_distance_equivalent']):
                    group = candidates
                    equivalence.append(proof | {'representative': candidates[0], 'equivalent': i})
                    break
        if group is None:
            classes.append([i])
        else:
            group.append(i)
    for row in measured:
        row.pop('_site_atoms', None)
        row.pop('_projected_target', None)
        row.pop('_locally_projected_target', None)
    status = ('JOINT_MEASUREMENT' if all('measurement_gap' not in x for x in measured)
              else 'JOINT_MEASUREMENT_WITH_GAPS')
    return {'status': 'JOINT_MEASUREMENT_BOUNDED_PREFIX' if truncated else status,
            **({'assignment_limit': max_assignments} if truncated else {}),
            **identity_report, 'assignments': measured,
            'mapping_conclusion': ('UNENUMERATED_ASSIGNMENTS' if truncated else 'UNIQUE' if len(assignments)==1 else
                                   'OBSERVED_SYMMETRY_EQUIVALENT' if len(classes)==1 else 'MULTIPLE_PHYSICAL_ASSIGNMENTS'),
            'equivalent_assignment_classes': classes, 'symmetry_proofs': equivalence}


def inspect_case(entry, assignment_limit, observation_limit):
    holo, candidate = entry['holo'], entry['candidate']
    identity = holo['identity']
    hb, hs, hm = open_original(holo['source_uri'], identity['pdb_id'], identity['revision'], identity['source_sha256'])
    cb, cs, cm = open_original(candidate['path'], candidate['pdb'], candidate['revision'], candidate['sha256'])
    required = identity['model_scope']
    if not required or len(set(required)) != len(required) or not set(required) <= set(hm):
        raise ValueError('required Holo model selection differs from deposited models')
    assemblies = sorted({a.name for a in cs.assemblies})
    receipt = {'id': entry['id'], 'holo_identity': identity, 'holo_original': holo['source_uri'],
               'candidate_original': candidate,
               'holo_experimental_methods': [gemmi.cif.as_string(m) for m in hb.find_values('_exptl.method')],
               'candidate_experimental_methods': [gemmi.cif.as_string(m) for m in cb.find_values('_exptl.method')],
               'holo_deposited_models': sorted(hm), 'candidate_deposited_models': sorted(cm),
               'candidate_assemblies': assemblies, 'observations': []}
    requested = len(required) * len(cm) * len(assemblies)
    if not requested or requested > observation_limit:
        return receipt | {'status': 'NO_DEPOSITED_ASSEMBLY' if not requested else 'MODEL_ASSEMBLY_BUDGET_EXHAUSTED',
                          'planned_observations': requested, 'observation_limit': observation_limit}
    for hnum in required:
        try:
            data = holo_view(hb, hs, hm[hnum], identity)
        except ValueError as error:
            receipt['observations'].append({'holo_model': hnum, 'status': 'HOLO_MODEL_SCOPE_NEEDS_REVIEW', 'detail': str(error)})
            continue
        for cnum, ass in product(sorted(cm), assemblies):
            row = inspect_observation(data, hs, cb, cs, cm[cnum], ass, assignment_limit)
            receipt['observations'].append(dict(holo_model=hnum, candidate_model=cnum, candidate_assembly=ass,
                                               holo_target_members=data[2], holo_target_connections=data[4],
                                               observed_holo_site=sorted(data[5]), holo_review_reasons=data[6], **row))
    return receipt | {'status': 'RESEARCH_MEASURED'}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--inputs', type=Path, required=True, help='fixed Holo and candidate originals with hashes')
    parser.add_argument('--output', type=Path, required=True, help='new research directory')
    parser.add_argument('--max-assignments', type=int, default=32)
    parser.add_argument('--max-observations', type=int, default=80)
    args = parser.parse_args()
    if args.max_assignments < 1 or args.max_observations < 1:
        parser.error('research budgets must be positive')
    rows = read_json(args.inputs)
    if not rows or len(rows) != len({row['id'] for row in rows}):
        parser.error('expected a nonempty, unique fixed input list')
    args.output.mkdir()
    result = {'started_utc': now(), 'inputs_sha256': sha(args.inputs), 'code_sha256': sha(Path(__file__)),
              'observations_are_research_evidence': True, 'cases': []}
    for row in rows:
        try:
            result['cases'].append(inspect_case(row, args.max_assignments, args.max_observations))
        except (OSError, ValueError, RuntimeError, KeyError, IndexError, np.linalg.LinAlgError) as error:
            result['cases'].append({'id': row['id'], 'status': 'TECHNICAL_GAP', 'detail': str(error)})
    result['finished_utc'] = now()
    result['case_counts'] = dict(Counter(case['status'] for case in result['cases']))
    write_json(args.output / 'complex_evidence.json', result)


if __name__ == '__main__':
    main()
