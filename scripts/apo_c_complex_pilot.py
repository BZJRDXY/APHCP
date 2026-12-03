"""Replay fixed complex Apo candidates while retaining each Assembly and model observation."""

import argparse
from collections import Counter, defaultdict
from itertools import islice, product
from pathlib import Path

import gemmi
import numpy as np
from scipy.spatial import cKDTree

from apo_c_chain_equivalence import assignment_evidence, symmetry_proof
from apo_c_pair import atom_pos, ca, exact_construct_containment, get_sequence, reference_positions, revision
from apo_c_pilot import now, read_json, sha, write_json
from apo_c_triplet_regression import connections_for_target, positive_heavy, residue_index, target_members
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


def chain_key(block, structure, label, rows):
    """Pair exact deposited monomers and one supported accession for these copies."""
    polymers = [(author, residue) for author, residue in rows
                if residue.entity_type == gemmi.EntityType.Polymer]
    if not polymers or len({r.entity_id for _, r in polymers}) != 1:
        return None
    entity = str(polymers[0][1].entity_id)
    ids = accessions(block, entity)
    if len(ids) != 1:
        return None
    record = structure.get_entity(entity)
    if record is None or not record.full_sequence:
        return None
    sequence = get_sequence(structure, polymers)
    if not sequence or 'X' in sequence or any(r.subchain != label for _, r in polymers):
        return None
    accession = next(iter(ids))
    authors = {author for author, _ in polymers}
    ref = reference_positions(block, accession, next(iter(authors))) if len(authors) == 1 else {}
    return accession, sequence, tuple(record.full_sequence), ref


def deposited_copy_alignment(holo, candidate, site_positions):
    """Map a common deposited construct or exact, uniquely placed terminal variant."""
    if holo is None or candidate is None or holo[0] != candidate[0]:
        return None
    span = exact_construct_containment(holo[1], candidate[1], site_positions)
    if span is not None:
        start_holo, start_apo, length = span
        if holo[2][start_holo-1:start_holo+length-1] == candidate[2][start_apo-1:start_apo+length-1]:
            return {start_holo+n: start_apo+n for n in range(length)}
    if len(holo)<4 or len(candidate)<4 or not holo[3] or not candidate[3]:
        return None
    reverse = {canonical: pos for pos, canonical in candidate[3].items()}
    if len(reverse) != len(candidate[3]):
        return None
    mapped = {p: reverse[u] for p,u in holo[3].items()
              if u in reverse and 0 < p <= len(holo[2]) and 0 < reverse[u] <= len(candidate[2])}
    # Require every site residue and a substantially matched deposited common construct.
    if (not set(site_positions) <= mapped.keys() or len(mapped) < .85*min(len(holo[2]),len(candidate[2]))
            or any(holo[2][p-1]!=candidate[2][mapped[p]-1] for p in site_positions)
            or sum(holo[2][p-1]==candidate[2][q-1] for p,q in mapped.items()) < .95*len(mapped)):
        return None
    return mapped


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


def holo_view(block, structure, model, identity):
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
    members, points, scope = fixed_target_scope(block, units, identity)
    keys = {key: chain_key(block, structure, units[key][1], units[key][2]) for key in bound}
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

def inspect_observation(holo_data, holo_structure, cb, cs, model, assembly, max_assignments):
    hi, identities, _, ligand, _, footprint, _ = holo_data[:7]
    ci = assembly_instances(cs, assembly, model, include_water=True)
    candidate_keys = {key: chain_key(cb, cs, label, rows) for key, (_, label, rows) in ci.items()}
    choices = {key: [] for key in identities}
    sequence_mappings = {}
    for hkey, identity in identities.items():
        positions = {n for key, n in footprint if key == hkey}
        for ckey, candidate in candidate_keys.items():
            mapping = deposited_copy_alignment(identity, candidate, positions)
            if mapping is not None:
                sequence_mappings[hkey, ckey] = mapping
                choices[hkey].append(ckey)
        choices[hkey].sort()
    if any(identity is None for identity in identities.values()):
        return {'status': 'HOLO_CHAIN_IDENTITY_NEEDS_REVIEW', 'copy_options': choices}
    compatible = joint_geometry_constraint(hi, ci, identities, footprint, sequence_mappings)
    assignments = list(islice(injective_assignments(choices, compatible), max_assignments + 1))
    if len(assignments) > max_assignments:
        return {'status': 'ASSIGNMENT_BUDGET_EXHAUSTED', 'copy_options': choices, 'assignment_limit': max_assignments}
    if not assignments:
        return {'status': 'NO_JOINT_DEPOSITED_CHAIN_ASSIGNMENT', 'copy_options': choices}
    measured = []
    for assignment in assignments:
        try:
            row = assignment_evidence(assignment, holo_structure, cs, cb, hi, ci, ligand,
                                      candidate_model_num=model.num, sequence_mappings=sequence_mappings,
                                      local_probe=True)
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
            {'holo_copy': h, 'candidate_copy': c, 'accession': identities[h][0],
             'mapped_construct_positions': len(sequence_mappings[h, c]),
             'holo_construct_positions': len(identities[h][2]),
             'candidate_construct_positions': len(candidate_keys[c][2]),
             'holo_monomers':identities[h][2],
             'candidate_monomers':candidate_keys[c][2],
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
    for i, observation in enumerate(measured):
        group = None
        if 'measurement_gap' not in observation:
            for candidates in classes:
                representative = measured[candidates[0]]
                if 'measurement_gap' in representative:
                    continue
                try:
                    proof = symmetry_proof(ci, assignments[candidates[0]], assignments[i], representative, observation)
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
    return {'status': 'JOINT_MEASUREMENT' if all('measurement_gap' not in x for x in measured) else 'JOINT_MEASUREMENT_WITH_GAPS',
            'copy_options': choices, 'assignments': measured,
            'mapping_conclusion': ('UNIQUE' if len(assignments)==1 else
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
