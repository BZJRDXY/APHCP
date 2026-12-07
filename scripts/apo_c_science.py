"""Provisional §05 decisions for a single experimental receptor chain."""
from collections import defaultdict
import re

import gemmi
import numpy as np
from scipy.spatial import cKDTree

from apo_c_literature import deposited_apo
from apo_c_site_guard import PERIPHERAL_STERIC, steric_margin
from apo_c_pair import align_coordinates, ca, get_sequence, reference_positions, reference_segments
from apo_c_triplet_regression import ccd_heavy_atoms, positive_heavy, residue_index
from holo_source_mapping import assembly_instances, connection_edges, observed_endpoint
from apo_c_triplet_regression import COVALENT_MODIFICATIONS, apo_connection_edges


RULE = 'single-chain-observed-site-v6'
COORDINATE_SITE_RULE = 'single-chain-coordinate-site-v4'
STANDARD = set('ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL'.split())


def text_value(block, tag):
    return gemmi.cif.as_string(block.find_value(tag) or '')


def bind_reviewed_holo_role(holo, review):
    """Bind an already approved role to the exact deposited Holo observation."""
    if review.get('system_id') != holo['system_id'] or review.get('identity') != holo['identity']:
        return {'status': 'IDENTITY_MISMATCH'}
    members = holo['target_members']
    if (holo.get('role') != 'REVIEW' or len(members) != 1 or holo['external_covalent_connections']
            or review.get('target_ccd') != members[0]['component']):
        return {'status': 'OUTSIDE_ROLE_REVIEW_SCOPE'}
    digest = review.get('review_source_sha256', '')
    if (review.get('assertion') != 'OBSERVED_BOUND_TARGET' or not isinstance(digest, str)
            or not re.fullmatch('[a-f0-9]{64}', digest) or not review.get('basis')):
        return {'status': 'UNSUPPORTED_REVIEW'}
    return {'status': 'REVIEWED_FIXED_INSTANCE', 'evidence': review}


def coordinate_role_annotation(holo):
    return {'status': 'CATALOG_ANNOTATION', 'historic_role': holo.get('role'),
            'evidence': holo.get('role_evidence')}


def deposited_target_role(holo, block, structure):
    historic = holo.get('role')
    if historic == 'PASS':
        return {'status': 'HISTORICAL_EVIDENCE', 'historic_role': historic,
                'evidence': holo.get('role_evidence')}
    review = holo.get('reviewed_holo_role', {})
    if review.get('status') == 'REVIEWED_FIXED_INSTANCE':
        return {**review, 'historic_role': historic}
    members = holo['target_members']
    if historic != 'REVIEW' or len(members) != 1 or holo['external_covalent_connections']:
        return {'status': 'UNRESOLVED', 'historic_role': historic}
    member = members[0]
    ccd = member['component'].upper()
    title = text_value(block, '_struct.title')
    instances = assembly_instances(structure, str(holo['identity']['assembly']), structure[0])
    actual = [(key, author, str(r.seqid)) for key, (_, _, rows) in instances.items()
              for author, r in rows if r.name.upper() == ccd and r.entity_type == gemmi.EntityType.NonPolymer]
    if actual != [(member['instance'], member['author_chain'], member['author_seq'])]:
        return {'status': 'UNRESOLVED', 'historic_role': historic, 'candidate_target_instances': actual}
    if (len(member['observed_heavy_atoms']) < 3 or len(holo['site_residues']) < 2
            or not re.search(r'\b(?:bound|complex(?:ed)?|inhibited)\b', title, re.I)
            or re.search(r'\b(?:unbound|unliganded|ligand.free|apo|without)\b', title, re.I)):
        return {'status': 'UNRESOLVED', 'historic_role': historic}
    # Treat a coordination complex as an explicit target token only if the
    # fixed deposition connects that metal to this particular ligand instance.
    linked = {}
    for edge in holo['target_connections']:
        flags = edge['target_endpoint_membership']
        if edge['kind'] != 'metalc' or sum(flags) != 1:
            continue
        ligand, metal = (edge['ends'][i] for i in (flags.index(True), flags.index(False)))
        if ligand['atom'] not in member['observed_heavy_atom_names']:
            continue
        metal_id = metal['ccd'].upper()
        if any(r.subchain == metal['label_asym'] and r.name == metal_id
               and author == metal['auth_asym']
               and str(r.seqid.num) == str(metal['auth_seq'])
               and any(a.element.is_metal and a.occ > 0 and a.name == metal['atom'] for a in r)
               for _, _, rows in instances.values() for author, r in rows):
            linked[metal_id + ccd] = edge['id']
    terms = [ccd, *linked]
    for row in block.find('_chem_comp.', ['id', 'name']):
        if gemmi.cif.as_string(row[0]).upper() == ccd:
            terms.append(gemmi.cif.as_string(row[1]).strip())
    term = next((t for t in terms if t and re.search(r'(?<!\w)' + re.escape(t) + r'(?!\w)', title, re.I)), None)
    if not term:
        return {'status': 'UNRESOLVED', 'historic_role': historic}
    return {'status': 'FIXED_DEPOSITION_INSTANCE', 'historic_role': historic,
            'field': '_struct.title', 'text': title, 'matched_term': term,
            'observed_instance': actual[0], 'coordination_record': linked.get(term),
            'source_sha256': holo['source_sha256']}


def primary_experiment(block):
    cat = block.get_mmcif_category('_citation.')
    for i, key in enumerate(cat.get('id', [])):
        if key == 'primary':
            return {k: cat[k][i] for k in ('title', 'pdbx_database_id_DOI', 'pdbx_database_id_PubMed') if k in cat}
    return {}


def experiment_record(block, holo_members, holo_block, binding_role):
    title = text_value(block, '_struct.title')
    growth = block.get_mmcif_category('_exptl_crystal_grow.').get('pdbx_details', [])
    target_codes = {v['component'] for v in holo_members}
    components = holo_block.get_mmcif_category('_chem_comp.')
    names = {code.lower() for code in target_codes}
    for i, code in enumerate(components.get('id', [])):
        if code in target_codes:
            for key in ('name', 'pdbx_synonyms'):
                name = str(components.get(key, [''] * len(components['id']))[i] or '')
                names.update(v.strip().lower() for v in re.split(r'[;]', name) if len(v.strip()) >= 5)
    terms = '|'.join(re.escape(v) for v in sorted(names, key=lambda name: (-len(name), name)))
    target = r'(?<!\w)(?:' + terms + r')(?!\w)'
    conflicts, explicit = [], []
    if re.search(r'\b(?:bound|complex(?:ed)? with)\b', title, re.I) and re.search(target, title, re.I):
        conflicts.append({'field': '_struct.title', 'text': title, 'reason': 'depositor title names the target'})
    for detail in filter(None, growth):
        lower = detail.lower()
        if re.search(r'\b(?:without|absence of|no added)\s+' + target, lower):
            explicit.append({'field': '_exptl_crystal_grow.pdbx_details', 'text': detail,
                             'basis': 'TARGET_EXPLICITLY_ABSENT_IN_DEPOSITION'})
        elif re.search(target, lower):
            conflicts.append({'field': '_exptl_crystal_grow.pdbx_details', 'text': detail})
        elif re.search(r'\b(?:co[- ]?crystallized with|soaked (?:with|in)|in the presence of)\b', lower):
            conflicts.append({'field': '_exptl_crystal_grow.pdbx_details', 'text': detail,
                              'reason': 'added component requires context'})
    apo_title = deposited_apo(title)
    cite, holo_cite = primary_experiment(block), primary_experiment(holo_block)
    common_citation = any(cite.get(key) and holo_cite.get(key) and
                          str(cite[key]).casefold() == str(holo_cite[key]).casefold()
                          for key in ('pdbx_database_id_DOI', 'pdbx_database_id_PubMed'))
    study = cite.get('title') or ''
    aliases = [binding_role.get('matched_term'), *sorted(names, key=lambda name: (-len(name), name))]
    bound_term = next((term for term in aliases if term
        and re.search(r'(?<!\w)' + re.escape(term) + r'[- ]bound\b', study, re.I)), None)
    paired_study = (apo_title and common_citation and bound_term
                    and study.casefold() == (holo_cite.get('title') or '').casefold()
                    and re.search(r'\b(?:apo|unliganded|ligand[- ]free)\b', study, re.I))
    if paired_study:
        explicit.append({'field': '_struct.title and _citation.title', 'basis': 'APO_ARM_OF_MATCHED_PRIMARY_EXPERIMENT',
                         'deposition_title': title, 'paired_primary_citation': cite, 'bound_target_term': bound_term})
    status = ('CONFLICT' if conflicts else 'EXPLICIT_UNBOUND' if explicit else
              'DEPOSITION_CONTEXT' if apo_title or re.search(r'\bnative\b', title, re.I) else 'NOT_ESTABLISHED')
    assoc = block.get_mmcif_category('_pdbx_database_related.')
    related = [{'entry': str(pdb).upper(), 'details': str(detail or '')}
               for db, pdb, detail in zip(*(assoc.get(k, ()) for k in ('db_name', 'db_id', 'details')))
               if str(db).upper() == 'PDB' and pdb]
    return {'status': status, 'evidence': explicit, 'title': title, 'method': text_value(block, '_exptl.method'),
            'growth_details': growth, 'citation': block.get_mmcif_category('_citation.'),
            'primary_citation': cite, 'holo_primary_citation': holo_cite, 'source_entry': text_value(block, '_entry.id'),
            'related_deposits': related,
            'preparation_conflicts_or_unresolved_additions': conflicts}


def site_metal_coordination(edges, assembly, instance, residues):
    """Resolve deposited coordination on the selected model and assembly copy."""
    operator, label, _ = assembly[instance]

    def residue_matches(end, author, residue):
        return (residue.subchain == end['label_asym'] and residue.name == end['ccd']
                and (not end['auth_asym'] or author == end['auth_asym'])
                and (not end['label_seq'] or str(residue.label_seq) == str(end['label_seq']))
                and (not end['auth_seq'] or str(residue.seqid.num) == str(end['auth_seq']))
                and residue.seqid.icode.strip() == str(end.get('insertion') or '').strip())

    def endpoint(end, key, op, author, residue):
        if not observed_endpoint(end, residue, author):
            return []
        return [{'instance': key, 'label_asym': residue.subchain, 'author_chain': author,
                 'author_seq': str(residue.seqid), 'label_seq': residue.label_seq, 'component': residue.name,
                 'atom': a.name, 'element': a.element.name, 'is_metal': a.element.is_metal,
                 'altloc': a.altloc if a.altloc != '\0' else '', 'occupancy': a.occ,
                 'xyz': [p.x, p.y, p.z]} for a in residue
                if a.name == end['atom'] and a.occ > 0 and
                (not end['altloc'] or a.altloc == end['altloc'])
                for p in [op.transform.apply(a.pos)]]

    records = []
    for edge in edges:
        if edge['kind'] != 'metalc':
            continue
        for i, site_end in enumerate(edge['ends']):
            if site_end['label_asym'] != label:
                continue
            matched = [(author, r) for author, r in residues if residue_matches(site_end, author, r)]
            if not matched:
                continue
            partner = edge['ends'][1-i]
            site_atoms = [a for author, r in matched for a in endpoint(site_end, instance, operator, author, r)]
            partner_atoms = [a for key, (op, subchain, rows) in assembly.items()
                             if subchain == partner['label_asym'] and operator.transform.approx(op.transform, 1e-6)
                             for author, r in rows if residue_matches(partner, author, r)
                             for a in endpoint(partner, key, op, author, r)]
            resolved = (len(site_atoms) == len(partner_atoms) == 1
                        and all(e['symmetry'] in (None, '1_555') for e in edge['ends'])
                        and (site_atoms[0]['is_metal'] or partner_atoms[0]['is_metal']))
            distance = float(np.linalg.norm(np.subtract(site_atoms[0]['xyz'], partner_atoms[0]['xyz']))) if resolved else None
            if resolved and (any(a['altloc'] for a in site_atoms + partner_atoms) or not 0 < distance <= 4):
                resolved = False
            records.append({'connection': edge, 'site_endpoint': i,
                            'site_atoms': site_atoms, 'partner_atoms': partner_atoms,
                            'status': 'COORDINATION_OBSERVED' if resolved else 'DECLARED_COORDINATION_UNRESOLVED',
                            'observed_distance_A': round(distance, 4) if distance is not None else None})
    return records


def component_key(row):
    return row['instance'], row['author_chain'], row['author_seq'], row['component']


def component_rows(assembly, component):
    instance, author, number, ccd = component_key(component)
    return [(chain, residue) for chain, residue in assembly[instance][2]
            if chain == author and str(residue.seqid) == number and residue.name == ccd]


def deposited_metal_shell(block, edges, assembly, metal, receptor, positions, target=None):
    if not metal['is_metal'] or metal['occupancy'] != 1:
        return None
    rows = component_rows(assembly, metal)
    if (len(rows) != 1 or len(rows[0][1]) != 1 or rows[0][1].entity_type != gemmi.EntityType.NonPolymer
            or ccd_heavy_atoms(block, metal['component']) != [metal['atom']]):
        return None

    # Resolve from the ion so contacts to water, target, or other partners are included.
    links = site_metal_coordination(edges, assembly, metal['instance'], rows)
    donors, target_linked = set(), False
    for link in links:
        if link['status'] != 'COORDINATION_OBSERVED' or link['site_atoms'][0] != metal:
            return None
        partner = link['partner_atoms'][0]
        if partner['instance'] == receptor and partner['label_seq'] in positions:
            donors.add((positions[partner['label_seq']], partner['component'], partner['atom'], partner['element']))
        elif target is not None and component_key(partner) == component_key(target):
            target_linked = True
        elif partner['component'] not in {'HOH', 'DOD'} or partner['element'] != 'O':
            return None

    if len({d[0] for d in donors}) < 2 or (target is not None and not target_linked):
        return None
    return {'metal': metal, 'mapped_protein_donors': sorted(donors), 'connections': links}


def retained_site_metal(contact, fit, projected, block, edges, assembly, obs, metal_links, holo_context):
    if fit is None or fit[2] > 1 or not projected or contact['kind'] != 'single_atom':
        return None
    member, probe, _ = projected[0]
    metal = next((link['partner_atoms'][0] for link in metal_links
                  if link['status'] == 'COORDINATION_OBSERVED'
                  and component_key(link['partner_atoms'][0]) == component_key(contact)), None)
    if metal is None:
        return None
    distance_to_target = float(probe.query(metal['xyz'])[0])
    if distance_to_target <= 2:
        return None
    site_map = {r['candidate_label_seq']: r['holo_label_seq'] for r in obs['mapped_site']
                if r['candidate_label_seq'] is not None}
    candidate = deposited_metal_shell(block, edges, assembly, metal, obs['instance'], site_map)
    if candidate is None:
        return None

    hblock, hs, holo = holo_context
    h_assembly = assembly_instances(hs, str(holo['identity']['assembly']), hs[0], include_water=True)
    h_edges = list(connection_edges(hblock))
    h_positions = {p: p for p in site_map.values()}
    target_links = site_metal_coordination(h_edges, h_assembly, member['instance'], component_rows(h_assembly, member))
    matches = {}
    for link in target_links:
        if link['status'] != 'COORDINATION_OBSERVED':
            continue
        h_metal = link['partner_atoms'][0]
        if any(h_metal[k] != metal[k] for k in ('component', 'element', 'atom')):
            continue
        original = deposited_metal_shell(hblock, h_edges, h_assembly, h_metal,
                                         holo['binding_instance'], h_positions, target=member)
        if original is None or original['mapped_protein_donors'] != candidate['mapped_protein_donors']:
            continue
        displacement = float(np.linalg.norm(np.asarray(h_metal['xyz']) @ fit[0] + fit[1] - metal['xyz']))
        if displacement <= 1:
            matches[component_key(h_metal)] = {'holo': original, 'candidate': candidate,
                                              'metal_displacement_after_local_fit_A': round(displacement, 4),
                                              'distance_to_locally_aligned_target_A': round(distance_to_target, 4)}
    return next(iter(matches.values())) if len(matches) == 1 else None


def domain_conflict(holo, hblock, block, entity, observation):
    common = entity.get('common_uniprot', [])
    if len(common) != 1 or entity.get('site_residues_covered_by_construct_sequence') != 0:
        return None
    author = observation.get('author_chain')
    h_authors = {x['author_chain'] for x in holo['site_residues']}
    if not author or len(h_authors) != 1:
        return None
    h_segments = reference_segments(hblock, common[0], next(iter(h_authors)))
    c_segments = reference_segments(block, common[0], author)
    site = []
    for row in holo['site_residues']:
        n = row['label_seq']
        mapped = {start + n - first for first, last, start, end in h_segments
                  if first <= n <= last and last - first == end - start}
        if len(mapped) != 1:
            return None
        site.extend(mapped)
    if site and c_segments and all(not start <= n <= end for n in site for _, _, start, end in c_segments):
        return {'accession': common[0], 'holo_site_uniprot_positions': sorted(site), 'candidate_reference_segments': c_segments}
    return None


def target_geometry(holo, holo_structure):
    inst = assembly_instances(holo_structure, str(holo['identity']['assembly']), holo_structure[0])
    op, _, rows = inst[holo['binding_instance']]
    residues = residue_index(rows)
    site = {row['label_seq'] for row in holo['site_residues']}
    members = []
    altlocs = set()
    for n in site:
        if any(a['altloc'] for a in positive_heavy(residues[n][1], op)):
            altlocs.add(n)
    for member in holo['target_members']:
        blank_target = [a['xyz'] for a in member['observed_heavy_atoms'] if not a['altloc']]
        if len(blank_target) < 3:
            continue
        tree = cKDTree(blank_target)
        footprint = set()
        for n in site:
            coords = [a['xyz'] for a in positive_heavy(residues[n][1], op) if not a['altloc']]
            if coords and min(tree.query(coords)[0]) <= 4:
                footprint.add(n)
        members.append((member, tree, footprint))
    return op, residues, members, altlocs, inst, holo['binding_instance']


def complete_altlocs(atoms, required):
    """Check each measured local conformation together with its shared atoms."""
    locations = {a['altloc'] for a in atoms if a['altloc']}
    return all(required <= {a['name'] for a in atoms if a['altloc'] in ('', alt)}
               for alt in locations)


def end_segments_only(positions, length):
    if not positions:
        return True
    shared = set(range(1, length + 1)).difference(positions)
    if not shared:
        return False
    first, last = min(shared), max(shared)
    return all(p < first or p > last for p in positions)


def compare_construct(alignment, hres, hop, holo_site, cres, op, site_coords, assemblies=None):
    left = alignment['unaligned_holo_positions']
    right = alignment['unaligned_candidate_positions']
    if not left and not right and alignment['identity_on_aligned_positions'] == 1:
        return {'status': 'IDENTICAL'}
    record = {'status': 'UNRESOLVED', 'unaligned_holo_positions': left,
              'unaligned_candidate_positions': right}
    if alignment.get('mismatches'):
        record['substitutions'] = alignment['mismatches']
    certified = alignment.get('terminal_substitutions', []) if alignment.get('native_end_evidence') else []
    if ((alignment['identity_on_aligned_positions'] != 1 and
         (not certified or alignment.get('mismatches') != certified))
            or not end_segments_only(left, alignment['query_length'])
            or not end_segments_only(right, alignment['candidate_length'])
            or (set(left) | {r['holo_label_seq'] for r in certified}).intersection(holo_site)):
        return record
    holo_coords = [a['xyz'] for p in holo_site for a in positive_heavy(hres[p][1], hop)]
    if alignment.get('native_ranges'):
        record['native_ranges'] = alignment['native_ranges']
        record['expression_tag_positions'] = alignment['expression_tag_positions']
        record['scope'] = 'observable_site_with_terminal_construct_difference'
    if alignment.get('native_end_evidence'):
        record['native_end_evidence'] = alignment['native_end_evidence']
    blocking = None
    holo_differences = sorted(set(left) | {r['holo_label_seq'] for r in certified})
    candidate_differences = sorted(set(right) | {r['candidate_label_seq'] for r in certified})
    for side, positions, index, operator, site in (('holo', holo_differences, hres, hop, holo_coords),
                                                  ('candidate', candidate_differences, cres, op, site_coords)):
        extension = []
        visible = []
        for p in positions:
            atoms = positive_heavy(index[p][1], operator) if p in index else []
            if atoms:
                visible.append(p)
                extension.extend(a['xyz'] for a in atoms)
        record[side + '_visible_terminal_positions'] = visible
        if extension and min(cKDTree(site).query(extension)[0]) <= 4:
            blocking = 'TERMINAL_RESIDUES_CONTACT_THE_OBSERVED_SITE'
        if alignment.get('native_ranges') and assemblies and extension:
            instances, receptor = assemblies[side]
            tree = cKDTree(extension)
            contacts = []
            for key, (other_op, _, rows) in instances.items():
                if key == receptor:
                    continue
                points = [a['xyz'] for _, res in rows if res.entity_type == gemmi.EntityType.Polymer
                          for a in positive_heavy(res, other_op)]
                if points and min(tree.query(points)[0]) <= 4:
                    contacts.append(key)
            record[side + '_terminal_interface_copies'] = sorted(contacts)
            if contacts and not blocking:
                blocking = 'TERMINAL_RESIDUES_CONTACT_ASSEMBLY_PARTNER'
    if blocking:
        return record | {'basis': blocking}
    return record | {'status': 'TERMINAL_ONLY_OUTSIDE_OBSERVED_SITE'}


def corresponding_peripheral_chain(candidate, contacts, projected, fit, holo_geometry,
                                  holo_structure, candidate_structure, holo_site):
    """Prove that a specific neighboring chain is retained outside the target volume."""
    if not projected or fit[2] > 1.0:
        return None
    if any(m['missing_ccd_heavy_atom_names'] != [] or any(a['altloc'] for a in m['observed_heavy_atoms'])
           for m, _, _ in projected):
        return None
    c_op, _, c_rows = candidate
    residues = [(author, r) for author, r in c_rows if r.entity_type == gemmi.EntityType.Polymer]
    keys = {(x['author_chain'], x['author_seq'], x['component']) for x in contacts}
    local = [r for author, r in residues if (author, str(r.seqid), r.name) in keys]
    observed = {r.label_seq: r for r in local}
    if len(local) != len(keys) or len(observed) != len(local) or None in observed:
        return None
    atoms = [a for _, r in residues for a in positive_heavy(r, c_op)]
    # Include every observed conformation when bounding the whole neighbor;
    # alternate atoms far from the pocket do not invalidate that bound.
    if not atoms:
        return None
    xyz = [a['xyz'] for a in atoms]
    distance = min(float(min(probe.query(xyz)[0])) for _, probe, _ in projected)
    if distance <= 4:
        return None
    seq = get_sequence(candidate_structure, residues)
    hop, hres, members, _, holo_assembly, receptor = holo_geometry
    site_tree = cKDTree([a['xyz'] for p in holo_site for a in positive_heavy(hres[p][1], hop)])
    matches = []
    for key, (h_op, _, h_rows) in holo_assembly.items():
        if key == receptor or not h_rows or any(r.entity_type != gemmi.EntityType.Polymer for _, r in h_rows):
            continue
        h_index = {r.label_seq: r for _, r in h_rows}
        if len(h_index) != len(h_rows) or not observed.keys() <= h_index.keys():
            continue
        if any(r.name != h_index[n].name for n, r in observed.items()) or get_sequence(holo_structure, h_rows) != seq:
            continue
        delta, local_points = [], []
        for n, r in observed.items():
            hs = positive_heavy(h_index[n], h_op)
            hc = [a['xyz'] for a in hs if a['name'] == 'CA' and not a['altloc']]
            cc = [a['xyz'] for a in positive_heavy(r, c_op) if a['name'] == 'CA' and not a['altloc']]
            if len(hc) != 1 or len(cc) != 1:
                break
            delta.append(float(np.linalg.norm(np.asarray(hc[0]) @ fit[0] + fit[1] - cc[0])))
            local_points.extend(a['xyz'] for a in hs)
        else:
            if max(delta) > 3 or min(site_tree.query(local_points)[0]) > 4:
                continue
            h_xyz = [a['xyz'] for _, r in h_rows for a in positive_heavy(r, h_op)]
            h_distance = min(float(min(tree.query(h_xyz)[0])) for _, tree, _ in members)
            if h_distance > 4:
                matches.append(dict(holo_instance=key, contact_label_positions=sorted(observed),
                                    max_contact_ca_displacement_A=round(max(delta), 4),
                                    holo_distance_to_target_A=round(h_distance, 4),
                                    candidate_distance_to_projected_target_A=round(distance, 4)))
    return matches[0] if len(matches) == 1 else None


def inspect_observation(obs, holo_geometry, structure, block, alignment, *, holo_metal_context=None,
                        holo_structure=None):
    hop, hres, members, holo_altlocs, holo_assembly, holo_receptor = holo_geometry
    assembly = assembly_instances(structure, str(obs['assembly']), structure[0], include_water=True)
    op, label, rows = assembly[obs['instance']]
    cres = residue_index(rows)
    coordinates, alpha_h, alpha_c = defaultdict(list), [], []
    candidate_altlocs, incomplete_altlocs = [], []
    for row in obs['mapped_site']:
        q, n = row['holo_label_seq'], row['candidate_label_seq']
        if n not in cres:
            continue
        residue = cres[n][1]
        atoms = positive_heavy(residue, op)
        holo_atoms = positive_heavy(hres[q][1], hop)
        required = {a['name'] for a in holo_atoms}
        if not complete_altlocs(holo_atoms, required) or not complete_altlocs(atoms, required):
            incomplete_altlocs.append(q)
        if any(a['altloc'] for a in atoms):
            candidate_altlocs.append(q)
        for a in atoms:
            coordinates[q].append(a)
        hca = next((a for a in holo_atoms if a['name'] == 'CA' and not a['altloc']), None)
        cca = next((a for a in atoms if a['name'] == 'CA' and not a['altloc']), None)
        hp, cp = (hca['xyz'] if hca else None), (cca['xyz'] if cca else None)
        if hp is not None and cp is not None:
            alpha_h.append(hp)
            alpha_c.append(cp)
    fit = None
    if len(alpha_h) >= 4 and np.linalg.matrix_rank(np.array(alpha_h) - np.mean(alpha_h, axis=0)) >= 2:
        fit = align_coordinates(np.array(alpha_h), np.array(alpha_c))
    linked_site = []
    positions = {str(r['author_seq']) for r in obs['mapped_site'] if 'author_seq' in r}
    label_positions = {str(r['candidate_label_seq']) for r in obs['mapped_site'] if r['candidate_label_seq'] is not None}
    edges = list(apo_connection_edges(block))
    for edge in edges:
        if edge['kind'] in COVALENT_MODIFICATIONS and any(end['label_asym'] == label and
                (str(end['label_seq']) in label_positions or str(end['auth_seq']) +
                 str(end.get('insertion') or '').replace('?', '').replace('.', '') in positions)
                for end in edge['ends']):
            linked_site.append(edge)
    metal_links = site_metal_coordination(
        edges, assembly, obs['instance'],
        [cres[n] for n in {row['candidate_label_seq'] for row in obs['mapped_site']} if n in cres])
    contacts = obs['actual_component_contacts'].get('nonwater', [])
    near = [c for c in contacts if c['atoms_within_4A_of_mapped_site'] > 0]
    ambiguous_ligands = []
    site_coords = [a['xyz'] for atoms in coordinates.values() for a in atoms]
    site_tree = cKDTree(site_coords)
    for instance, (comp_op, _, residues) in assembly.items():
        if instance == obs['instance']:
            continue
        for author, residue in residues:
            if residue.entity_type == gemmi.EntityType.Polymer or residue.is_water():
                continue
            zero = []
            for atom in residue:
                if atom.occ == 0 and not atom.element.is_hydrogen:
                    p = comp_op.transform.apply(atom.pos)
                    zero.append([p.x, p.y, p.z])
            if zero and min(site_tree.query(zero)[0]) <= 4:
                ambiguous_ligands.append({'instance': instance, 'component': residue.name, 'author_chain': author,
                                          'author_seq': str(residue.seqid)})
    assignments, unresolved, companions = [], [], []
    # Collect neighboring protein residues by assembly copy for a footprint
    # check against the real atoms of the complete partner.
    protein_contacts = defaultdict(list)
    for contact in near:
        if contact['kind'] == 'polymer':
            protein_contacts[contact['instance']].append(contact)
    projected = [(member, cKDTree(tree.data @ fit[0] + fit[1]), footprint)
                 for member, tree, footprint in members] if fit and fit[2] <= 2 else []
    for instance, contacts_in_copy in protein_contacts.items():
        c_op, _, c_rows = assembly[instance]
        keys = {(x['author_chain'], x['author_seq']) for x in contacts_in_copy}
        atoms = [a['xyz'] for author, r in c_rows if (author, str(r.seqid)) in keys
                 for a in positive_heavy(r, c_op) if not a['altloc']]
        if not atoms:
            continue
        real_tree = cKDTree(atoms)
        touched = {q for q, aa in coordinates.items() if
                   (blank := [a['xyz'] for a in aa if not a['altloc']]) and min(real_tree.query(blank)[0]) <= 4}
        for member, probe, footprint in projected:
            shared = sorted(touched & footprint)
            overlap = int(np.count_nonzero(probe.query(atoms)[0] <= 2))
            if len(shared) >= 2 and overlap >= 3:
                assignments.append({'kind': 'POLYMER_PARTNER', 'component_instance': instance,
                                    'component': 'protein_partner', 'holo_member': member['component'],
                                    'residues': sorted(keys), 'shared_actual_contact_positions': shared,
                                    'candidate_heavy_atoms_within_2A_of_probe': overlap})
    peripheral = {}
    for contact in near:
        if contact['kind'] == 'polymer':
            instance = contact['instance']
            if any(x['component_instance'] == instance for x in assignments):
                continue
            if instance not in peripheral:
                peripheral[instance] = None if holo_structure is None else corresponding_peripheral_chain(
                    assembly[instance], protein_contacts[instance], projected, fit, holo_geometry,
                    holo_structure, structure, coordinates)
            if peripheral[instance] is None:
                unresolved.append(contact)
            else:
                companions.append(contact | {'basis': 'CORRESPONDING_PERIPHERAL_PROTEIN_COPY',
                                             'partner_evidence': peripheral[instance]})
            continue
        c_op, _, c_rows = assembly[contact['instance']]
        partners = [res for author, res in c_rows if author == contact['author_chain'] and
                    str(res.seqid) == contact['author_seq'] and res.name == contact['component']]
        if len(partners) != 1:
            unresolved.append(contact)
            continue
        atoms = [a for a in positive_heavy(partners[0], c_op) if not a['altloc']]
        expected = ccd_heavy_atoms(block, contact['component'])
        if any(c['connection']['ends'][1-c['site_endpoint']]['label_asym'] == contact['label_asym']
               and c['connection']['ends'][1-c['site_endpoint']]['ccd'] == contact['component']
               and str(c['connection']['ends'][1-c['site_endpoint']]['auth_seq']) == str(partners[0].seqid.num)
               for c in metal_links):
            retained = None if holo_metal_context is None else retained_site_metal(
                contact, fit, projected, block, edges, assembly, obs, metal_links, holo_metal_context)
            if retained is None:
                unresolved.append(contact | {'basis': 'DEPOSITED_SITE_COORDINATION'})
            else:
                companions.append(contact | {'basis': 'MATCHED_DEPOSITED_METAL_COFACTOR', 'coordination': retained})
            continue
        if (len(atoms) == 1 and expected == [atoms[0]['name']]
                and fit and fit[2] <= 1 and projected
                and all(m['missing_ccd_heavy_atom_names'] == [] for m, _, _ in projected)):
            distance = min(float(probe.query(atoms[0]['xyz'])[0]) for _, probe, _ in projected)
            if distance > 4:
                companions.append(contact | {'basis': 'DEPOSITED_MONATOMIC_COMPONENT_OUTSIDE_OBSERVED_TARGET_FOOTPRINT',
                                            'distance_to_locally_aligned_target_A': round(distance, 4)})
                continue
        if len(atoms) < 3:
            unresolved.append(contact)
            continue
        xyz = np.array([a['xyz'] for a in atoms])
        tree = cKDTree(xyz)
        touched = {q for q, aa in coordinates.items() if
                   (blank := [a['xyz'] for a in aa if not a['altloc']]) and min(tree.query(blank)[0]) <= 4}
        before = len(assignments)
        for member, target_tree, footprint in members:
            shared = sorted(touched & footprint)
            if len(shared) < 2:
                continue
            overlap = 0
            if fit and fit[2] <= 2:
                rot, shift, _ = fit
                predicted = target_tree.data @ rot + shift
                overlap = int(np.count_nonzero(cKDTree(predicted).query(xyz)[0] <= 2))
            if contact['component'] == member['component'] or overlap >= 3:
                assignments.append({'kind': 'TARGET' if contact['component'] == member['component'] else 'OTHER',
                                    'component': contact['component'], 'component_instance': contact['instance'],
                                    'component_author_chain': contact['author_chain'],
                                    'component_author_seq': contact['author_seq'], 'holo_member': member['component'],
                                    'shared_actual_contact_positions': shared,
                                    'candidate_heavy_atoms_within_2A_of_probe': overlap,
                                    'local_alignment_ca_count': len(alpha_h),
                                    'compatible_atom_scope': 'positive occupancy, blank altloc on measured atoms',
                                    'local_ca_rmsd_A': round(fit[2], 4) if fit else None})
        if len(assignments) == before:
            unresolved.append(contact)
    return {'operator': str(op.name), 'author_chain': next((row['author_chain'] for row in obs['mapped_site']
                                                                      if row.get('author_chain')), None),
            'local_alignment_ca_count': len(alpha_h), 'local_ca_rmsd_A': round(fit[2], 4) if fit else None,
            'near_nonwater_instances': near, 'occupied_subsites': assignments, 'covalent_site_links': linked_site,
            'site_metal_coordination': metal_links,
            'noncompetitive_companions': companions, 'unresolved_nonwater_contacts': unresolved,
            'zero_occupancy_nearby_components': ambiguous_ligands,
            'holo_site_altloc_positions': sorted(holo_altlocs),
            'candidate_site_altloc_positions': candidate_altlocs,
            'incomplete_site_altloc_positions': incomplete_altlocs,
            'construct_comparison': compare_construct(alignment, hres, hop,
                [r['holo_label_seq'] for r in obs['mapped_site']], cres, op, site_coords,
                {'holo': (holo_assembly, holo_receptor), 'candidate': (assembly, obs['instance'])})}



def exact_sequence_identity_fallback(entity, observation, facts, missing):
    """Use coordinate-backed exact sequence identity when chain SIFTS is absent.

    This is intentionally narrow. It requires exact aligned sequence identity,
    no mismatches, a fully observed mapped target site, and only terminal
    construct differences outside the observed site. A UniProt accession alone
    never activates this path.
    """
    alignment = entity.get('sequence_alignment') or {}
    if alignment.get('identity_on_aligned_positions') != 1.0:
        return False
    if alignment.get('mismatches') or not alignment.get('paired_positions'):
        return False
    if missing or observation.get('status') != 'ACTUAL_CONTACTS_MEASURED':
        return False
    construct = facts.get('construct_comparison') or {}
    if construct.get('status') not in {'IDENTICAL', 'TERMINAL_ONLY_OUTSIDE_OBSERVED_SITE'}:
        return False
    return all(
        row.get('same_residue_component')
        and row.get('observed_positive_heavy_atoms')
        and not row.get('missing_relative_holo_heavy_atoms')
        for row in observation.get('mapped_site') or []
    )

def coordinate_target_blockers(holo):
    members = holo['target_members']
    if len(members) != 1:
        return ['multiple_target_members']
    member = members[0]
    blockers = []
    if member['entity_type'] != 'EntityType.NonPolymer':
        blockers.append('not_one_nonpolymer_ligand')
    if len(member['observed_heavy_atoms']) < 3:
        blockers.append('fewer_than_three_observed_heavy_atoms')
    if member['missing_ccd_heavy_atom_names'] != []:
        blockers.append('incomplete_or_unverified_ligand')
    if holo['external_covalent_connections']:
        blockers.append('external_covalent_link')
    return blockers


def peripheral_nonpolymer_evidence(holo_structure, candidate, holo_geometry, obs, facts, block,
                                   *, residue_mapping=None, verify_steric_surfaces=False):
    """Require consistent local projections and observed atoms around the complete target."""
    hop, hres, members, _, holo_assembly, receptor = holo_geometry
    if (len(members) != 1 or facts['occupied_subsites']
            or (facts['site_metal_coordination'] and not verify_steric_surfaces)):
        return []
    member, target, footprint = members[0]
    contacts = facts['unresolved_nonwater_contacts']
    if verify_steric_surfaces:
        contacts = [c for c in contacts if c['kind'] == 'nonpolymer' and c['component'] != member['component']]
    if not contacts or any(c['kind'] != 'nonpolymer' or c['component'] == member['component'] for c in contacts):
        return []
    assembly = assembly_instances(candidate, str(obs['assembly']), candidate[0], include_water=True)
    cop, _, rows = assembly[obs['instance']]
    cres = residue_index(rows)
    if residue_mapping is None:
        hseq = ''.join(get_sequence(holo_structure, holo_assembly[receptor][2]))
        cseq = ''.join(get_sequence(candidate, rows))
        if hseq == cseq:
            offset = 0
        elif cseq.count(hseq) == 1:
            offset = cseq.index(hseq)
        elif hseq.count(cseq) == 1:
            offset = -hseq.index(cseq)
        else:
            return []
        residue_mapping = {i: i + offset for i in hres}
    mapped = {r['holo_label_seq']: r['candidate_label_seq'] for r in obs['mapped_site']}
    if footprint != set(mapped) or any(residue_mapping.get(i) != j for i, j in mapped.items()):
        return []

    anchors = []
    for i in sorted(hres):
        j = residue_mapping.get(i)
        if j not in cres or hres[i][1].name != cres[j][1].name:
            continue
        atoms = [[a['xyz'] for a in positive_heavy(res, op) if a['name'] == 'CA' and not a['altloc']]
                 for res, op in ((hres[i][1], hop), (cres[j][1], cop))]
        if all(len(group) == 1 for group in atoms):
            h, c = (group[0] for group in atoms)
            anchors.append((i, float(target.query(h)[0]), h, c))

    def project(rows):
        if len(rows) < 4:
            return None
        x, y = (np.asarray(points) for points in zip(*[(a[2], a[3]) for a in rows]))
        if min(np.linalg.matrix_rank(p - p.mean(0)) for p in (x, y)) < 2:
            return None
        rotation, shift, rmsd = align_coordinates(x, y)
        if rmsd <= 1:
            return target.data @ rotation + shift
        return None

    local = [a for a in anchors if a[0] in footprint]
    projection = project(local)
    if projection is None:
        return []
    fits = [(len(local), projection)]
    for shell in (6., 8., 10., 12.):
        extra = [a for a in anchors if a[1] <= shell or a[0] in footprint]
        if len(extra) == len(local):
            continue
        probe = project(extra)
        if probe is not None and np.max(np.linalg.norm(probe - projection, axis=1)) <= 1:
            fits.append((len(extra), probe))
            break
    if len(fits) != 2:
        return []
    probes = [cKDTree(points) for _, points in fits]
    elements = [a['element'] for a in member['observed_heavy_atoms'] if not a['altloc']]
    evidence = []
    for instance, (op, _, residues) in assembly.items():
        for author, residue in residues:
            if residue.is_water() or (instance == obs['instance'] and residue.entity_type == gemmi.EntityType.Polymer):
                continue
            atoms = [a for a in residue if not a.element.is_hydrogen]
            if not atoms:
                continue
            points = [list(op.transform.apply(a.pos)) for a in atoms]
            distances = [float(min(probe.query(points)[0])) for probe in probes]
            margins = []
            if verify_steric_surfaces and min(distances) < 6:
                margins = [steric_margin(points_from_fit, elements, points, [a.element.name for a in atoms])
                           for _, points_from_fit in fits]
                # A newly routed copy needs a clear assembly in both poses.
                if any(m is None or m < 0 for m in margins):
                    return []
            elif not verify_steric_surfaces and min(distances) <= 4:
                return []
            for contact in contacts:
                if (contact['instance'], contact['author_chain'], contact['author_seq'], contact['component']) != (
                        instance, author, str(residue.seqid), residue.name):
                    continue
                names = ccd_heavy_atoms(block, residue.name)
                if (len(atoms) < 3 or sorted(a.name for a in atoms) != names
                        or any(a.occ < .95 or a.altloc not in ('\0', ' ', '.', '?') for a in atoms)
                        or (not verify_steric_surfaces and min(distances) <= 5)):
                    return []
                measured = {'projection_anchor_counts': [n for n, _ in fits],
                            'component_distance_to_projected_target_A': [round(d, 4) for d in distances]}
                if verify_steric_surfaces:
                    measured.update(basis=PERIPHERAL_STERIC,
                                    surface_margin_A=[None if m is None else round(m, 5) for m in margins])
                else:
                    measured['basis'] = 'PERIPHERAL_NONPOLYMER_STABLE_LOCAL_FITS'
                evidence.append(contact | measured)
    return evidence if len(evidence) == len(contacts) else []


def corroborated_site_mapping(holo, holo_block, candidate_block, observation, accession):
    # Use the deposited reference independently of the sequence alignment before measuring a changed construct.
    authors = {r['author_chain'] for r in holo['site_residues']}
    if len(authors) != 1:
        return {}
    h_positions = reference_positions(holo_block, accession, next(iter(authors)))
    c_positions = reference_positions(candidate_block, accession, observation['author_chain'])
    inverse = {position: label for label, position in c_positions.items()}
    return {label: inverse[position] for label, position in h_positions.items() if position in inverse}


def compare_deposited_site_variant(holo, hblock, cblock, hs, cs, entity, obs, comparison, *, trace=None):
    """Accept position-specific structural comparability with fully measured local support."""
    def hold(reason, **evidence):
        if trace is not None:
            trace.update(reason=reason, **evidence)
        return None

    if comparison["status"]!="UNRESOLVED" or len(entity.get("common_uniprot",()))!=1:
        return hold("COMMON_ACCESSION_UNRESOLVED")
    ref,=entity["common_uniprot"]
    hi=assembly_instances(hs,holo["identity"]["assembly"],hs[0],include_water=True)
    ci=assembly_instances(cs,obs["assembly"],cs[0],include_water=True)
    hk,ck=holo["binding_instance"],obs["instance"]
    ho,_,hrows=hi[hk]
    co,_,crows=ci[ck]
    ha = {a for a,r in hrows if r.entity_type==gemmi.EntityType.Polymer}
    if len(ha)!=1:
        return hold("HOLO_AUTHOR_CHAIN_UNRESOLVED")
    href=reference_positions(hblock,ref,next(iter(ha)))
    cref=reference_positions(cblock,ref,obs["author_chain"])
    site=obs["mapped_site"]
    register={r["holo_label_seq"]:r["candidate_label_seq"] for r in site
              if r.get("same_residue_component") and not r.get("missing_relative_holo_heavy_atoms")}
    if len(register)!=len(site) or any(i not in href or href[i]!=cref.get(j) for i,j in register.items()):
        return hold("SITE_REFERENCE_REGISTER_UNRESOLVED")
    sh,sc=residue_index(hrows),residue_index(crows)
    hra={a: a0 for a,a0 in href.items() if a in sh}
    cra={a0: a for a,a0 in cref.items() if a in sc}
    if len(cra)!=sum(label in sc for label in cref):
        return hold("CANDIDATE_REFERENCE_REGISTER_NOT_UNIQUE")
    difference=[set(comparison.get("unaligned_holo_positions",())),set(comparison.get("unaligned_candidate_positions",()))]
    for change in comparison.get("substitutions",()):
        difference[0].add(change["holo_label_seq"])
        difference[1].add(change["candidate_label_seq"])
    for side, field in (("holo", "query_length"), ("candidate", "candidate_length")):
        changed = list(comparison.get(f"unaligned_{side}_positions", ()))
        if not end_segments_only(changed, entity["sequence_alignment"][field]):
            return hold("INTERNAL_UNALIGNED_REGION_REQUIRES_EVIDENCE", side=side, label_seq=sorted(changed))

    def assess(rows, operator, system, selected, pocket, changed, side):
        p=np.array([a["xyz"] for i in pocket for a in positive_heavy(rows[i][1],operator)])
        if len(p)<3:
            return hold("POCKET_SUPPORT_NOT_OBSERVED", side=side)
        unseen = sorted(i for i in changed if i not in rows or not positive_heavy(rows[i][1],operator))
        if unseen:
            return hold("CHANGED_POSITIONS_NOT_OBSERVED", side=side, label_seq=unseen)
        tree=cKDTree(p)
        support={i for i,(_,r) in rows.items() if (a:=positive_heavy(r,operator)) and
                 min(tree.query([x["xyz"] for x in a])[0])<=6}
        if support&changed:
            return hold("CHANGED_POSITIONS_CONTACT_LOCAL_SUPPORT", side=side, label_seq=sorted(support & changed))
        if changed:
            changed_atoms = [a["xyz"] for i in changed for a in positive_heavy(rows[i][1], operator)]
            for key, (op, _, members) in system.items():
                if key == selected:
                    continue
                xyz = np.asarray([a["xyz"] for _, r in members if r.entity_type == gemmi.EntityType.Polymer
                                  for a in positive_heavy(r, op)])
                if not len(xyz):
                    continue
                near = xyz[tree.query(xyz)[0] < 6]
                if len(near) and min(cKDTree(near).query(changed_atoms)[0]) <= 4:
                    return hold("CHANGED_POSITIONS_CONTACT_ASSEMBLY_INTERFACE", side=side)
        return support
    near_h=assess(sh,ho,hi,hk,set(register),difference[0],"holo")
    if near_h is None:
        return None
    near_c=assess(sc,co,ci,ck,set(register.values()),difference[1],"candidate")
    if near_c is None:
        return None
    if any(p not in hra or hra[p] not in cra for p in near_h):
        return hold("HOLO_SUPPORT_REFERENCE_REGISTER_UNRESOLVED")
    inverse_h={canonical:p for p,canonical in hra.items()}
    if len(inverse_h)!=len(hra) or any(p not in cref or cref[p] not in inverse_h for p in near_c):
        return hold("CANDIDATE_SUPPORT_REFERENCE_REGISTER_UNRESOLVED")
    support={(i,cra[hra[i]]) for i in near_h}|{(inverse_h[cref[j]],j) for j in near_c}
    witness=[]
    holo_ca,candidate_ca=[],[]
    for i,j in sorted(support):
        h,c=sh[i][1],sc[j][1]
        ah={a["name"] for a in positive_heavy(h,ho) if not a["altloc"]}
        ac={a["name"] for a in positive_heavy(c,co) if not a["altloc"]}
        if h.name!=c.name or not ah or not ah<=ac:
            return hold("LOCAL_SUPPORT_ATOM_CORRESPONDENCE_UNRESOLVED", holo_label_seq=i, candidate_label_seq=j)
        hx,cx=ca(h,ho),ca(c,co)
        if hx is not None and cx is not None:
            holo_ca.append(hx)
            candidate_ca.append(cx)
        witness.append([i,j])
    if len(holo_ca)<4:
        return hold("LOCAL_SUPPORT_CA_ANCHORS_INSUFFICIENT")
    h,c=np.asarray(holo_ca),np.asarray(candidate_ca)
    if min(np.linalg.matrix_rank(a-a.mean(axis=0)) for a in (h,c))<2:
        return hold("LOCAL_SUPPORT_CA_ANCHORS_DEGENERATE")
    rot,trans,rms=align_coordinates(h,c)
    if rms>1.5 or max(np.linalg.norm(h@rot+trans-c,axis=1))>2:
        return hold("LOCAL_SUPPORT_FIT_UNSTABLE")
    return comparison | {"status":"DEPOSITED_VARIANT_WITH_OBSERVED_SITE_SUPPORT","variant_accession":ref,
                         "support_pairs":witness,"local_support_ca_rmsd_A":round(rms,4),
                         "scope":"specified_observable_structure_site_not_functional_equivalence"}


def decide_candidate(holo, prepared, evidence, literature=None, *, coordinate_site=False,
                     review_peripheral_nonpolymer=False, review_peripheral_context=False, review_site_variants=False):
    rule = COORDINATE_SITE_RULE if coordinate_site else RULE
    if evidence['status'] != 'SOURCE_AND_ENTITY_READ':
        technical = evidence['status'] not in {'SOURCE_ENTITY_NOT_RESOLVED', 'SOURCE_REVISION_CONFLICT_REQUIRES_REVIEW'}
        return {'rule': rule, 'status': 'TECHNICAL_GAP' if technical else 'REVIEW', 'reasons': [evidence['status']],
                'candidate_experiment': {'status': 'NOT_ASSESSED'}, 'delivery_eligible': False}
    hblock, hs, _, _, _ = prepared
    block = gemmi.cif.read(evidence['candidate_source']['path']).sole_block()
    structure = gemmi.make_structure_from_block(block)
    binding_role = coordinate_role_annotation(holo) if coordinate_site else deposited_target_role(holo, hblock, hs)
    experimental = experiment_record(block, holo['target_members'], hblock, binding_role)
    experimental.update(fixed_revision=evidence['candidate_source']['revision'],
                        source_sha256=evidence['candidate_source']['sha256'])
    hgeom = target_geometry(holo, hs)
    models = [m.num for m in structure]
    members = holo['target_members']
    ordinary_target = (len(members) == 1 and members[0]['entity_type'] == 'EntityType.NonPolymer'
                       and len(members[0]['observed_heavy_atoms']) >= 3
                       and not holo['external_covalent_connections'])
    complete_target = not coordinate_target_blockers(holo)
    holo_metal_context = (hblock, hs, holo) if coordinate_site and complete_target and any(
        edge['kind'] == 'metalc' for edge in holo['target_connections']) else None
    target_alt = any(a['altloc'] for m in members for a in m['observed_heavy_atoms'])
    target_alt_complete = all(complete_altlocs(m['observed_heavy_atoms'],
                                              set(m['observed_heavy_atom_names'])) for m in members)
    observations = []
    pending_experiment = []
    for entity in evidence.get('entities', []):
        obs_rows = entity.get('assembly_observations', [])
        for obs in obs_rows:
            if (coordinate_site and evidence.get('candidate_sifts_error') and not entity.get('common_uniprot')
                    and 'deposited_identity_proof' not in obs):
                obs['decision'] = {'status': 'TECHNICAL_GAP', 'reasons': ['CANDIDATE_MAPPING_FETCH_FAILED'],
                                   'site_observation': {'status': 'UNAVAILABLE'}, 'delivery_eligible': False}
                observations.append(obs)
                continue
            if obs['status'] != 'ACTUAL_CONTACTS_MEASURED':
                conflict = domain_conflict(holo, hblock, block, entity, obs)
                if conflict:
                    obs['decision'] = {'status': 'SCIENTIFIC_EXCLUSION', 'reasons': ['NO_CANONICAL_TARGET_DOMAIN_COVERAGE'],
                                       'domain_conflict': conflict}
                else:
                    obs['decision'] = {'status': 'TECHNICAL_GAP' if obs['status'] == 'TECHNICAL_FAILURE' else 'REVIEW',
                                       'reasons': [obs['status']],
                                       'unknown_holo_positions': [x['holo_label_seq'] for x in obs.get('mapped_site', [])]}
                obs['decision']['site_observation'] = {'status': 'UNAVAILABLE',
                    'observed_model': obs.get('model'), 'assembly': obs.get('assembly'), 'instance': obs.get('instance')}
                obs['decision']['delivery_eligible'] = False
                observations.append(obs)
                continue
            identity = len(entity.get('common_uniprot', [])) == 1
            identity_basis = 'UNRESOLVED'
            if 'sifts_chain_mappings' in entity:
                identity = identity and any(m['struct_asym_id'] == obs['label_asym'] for rows in
                                           entity['sifts_chain_mappings'].values() for m in rows)
            if identity:
                identity_basis = 'SIFTS_CHAIN'
            facts = inspect_observation(obs, hgeom, structure, block, entity['sequence_alignment'],
                                        holo_metal_context=holo_metal_context,
                                        holo_structure=hs if coordinate_site and complete_target else None)
            missing = [row['holo_label_seq'] for row in obs['mapped_site']
                       if not row.get('observed_positive_heavy_atoms') or
                       not row.get('same_residue_component') or row.get('missing_relative_holo_heavy_atoms')]
            if not identity and exact_sequence_identity_fallback(entity, obs, facts, missing):
                identity = True
                identity_basis = 'EXACT_SEQUENCE_FALLBACK'
            if 'deposited_identity_proof' in obs:
                identity = bool(obs['deposited_identity_proof'])
                identity_basis = 'SAME_DEPOSITED_CONSTRUCT_AND_SITE' if identity else 'UNRESOLVED'
            reasons = []
            if not identity:
                reasons.append('IDENTITY_NOT_RESOLVED_FOR_CHAIN')
            if not complete_target:
                reasons.append('HOLO_TARGET_PARTIAL_OR_COMPLEX')
            if holo.get('role') not in ('PASS', 'REVIEW'):
                reasons.append('HOLO_ROLE_OUTSIDE_SCOPE')
            if not all(holo.get('qc', {}).get(k) == 'PASS' for k in
                    ('coordinate_identity', 'experimental_fidelity', 'topology', 'partner_scope_qc')):
                reasons.append('HOLO_SCOPE_QC_PENDING')
            if missing:
                reasons.append('MAPPED_SITE_NOT_FULLY_OBSERVED')
            if facts['construct_comparison']['status'] == 'UNRESOLVED':
                variant_trace = {}
                reconsider = (compare_deposited_site_variant(holo,hblock,block,hs,structure,entity,obs,
                                                             facts['construct_comparison'], trace=variant_trace)
                              if review_site_variants and identity and complete_target and not missing
                              and experimental['method']=='X-RAY DIFFRACTION' and len(structure)==len(hs)==1 else None)
                if reconsider is None:
                    reasons.append('CONSTRUCT_DIFF_REQUIRES_REVIEW')
                    if variant_trace:
                        facts['construct_comparison'] = dict(facts['construct_comparison'], variant_review=variant_trace)
                else:
                    facts['construct_comparison'] = reconsider
            has_altlocs = target_alt or facts['candidate_site_altloc_positions'] or facts['holo_site_altloc_positions']
            # The union of measured conformations can establish absence of nearby components.
            # A real contact with alternate positions needs assessment in compatible conformations.
            altloc_pending = bool(has_altlocs and (not target_alt_complete
                or facts['incomplete_site_altloc_positions'] or facts['near_nonwater_instances']))
            if altloc_pending:
                reasons.append('ALTERNATE_CONFORMATIONS_REQUIRE_REVIEW')
            # A missing observed residue establishes incompleteness, not a chemical modification.
            # Keep the historical adjudicator's labels when replaying its original policy.
            modified_site = any(row.get('component') not in STANDARD for row in obs['mapped_site']
                                if row.get('component') or not coordinate_site)
            if facts['covalent_site_links'] or modified_site:
                reasons.append('SITE_MODIFICATION_OR_COVALENT_CONTEXT')
            retained_metals = {component_key(row) for row in facts['noncompetitive_companions']
                               if row['basis'] == 'MATCHED_DEPOSITED_METAL_COFACTOR'}
            unresolved_metal = any(link['status'] != 'COORDINATION_OBSERVED'
                                   or component_key(link['partner_atoms'][0]) not in retained_metals
                                   for link in facts['site_metal_coordination'])
            if unresolved_metal:
                reasons.append('SITE_METAL_COORDINATION_REQUIRES_REVIEW')
            if facts['unresolved_nonwater_contacts']:
                reasons.append('NONWATER_CONTACT_IN_MAPPED_SITE')
            if facts['zero_occupancy_nearby_components']:
                reasons.append('DEPOSITED_NEARBY_COMPONENT_HAS_ZERO_OCCUPANCY')
            if not coordinate_site and experimental['preparation_conflicts_or_unresolved_additions']:
                reasons.append('EXPERIMENT_PREPARATION_CONTEXT_REQUIRES_REVIEW')
            if experimental['method'] != 'X-RAY DIFFRACTION' or len(structure) != 1 or len(hs) != 1:
                reasons.append('METHOD_OR_MODEL_OUTSIDE_ORDINARY_SCOPE')
            if review_peripheral_nonpolymer and reasons == ['NONWATER_CONTACT_IN_MAPPED_SITE'] and not has_altlocs:
                peripheral = peripheral_nonpolymer_evidence(hs, structure, hgeom, obs, facts, block)
                if peripheral:
                    facts['noncompetitive_companions'].extend(peripheral)
                    facts['unresolved_nonwater_contacts'] = []
                    reasons.remove('NONWATER_CONTACT_IN_MAPPED_SITE')
            elif (review_peripheral_nonpolymer and not has_altlocs and identity_basis == 'SIFTS_CHAIN'
                    and set(reasons) == {'CONSTRUCT_DIFF_REQUIRES_REVIEW', 'NONWATER_CONTACT_IN_MAPPED_SITE'}):
                accession, = entity['common_uniprot']
                anchored = corroborated_site_mapping(holo, hblock, block, obs, accession)
                if anchored:
                    measured = peripheral_nonpolymer_evidence(hs, structure, hgeom, obs, facts, block,
                                                              residue_mapping=anchored)
                    if measured:
                        # This only resolves the assembly measurement. Construct comparability and
                        # independent crystal-neighborhood clearance are still required for use.
                        facts['peripheral_component_diagnostics'] = {
                            'scope': 'assembly_projection_only_construct_unresolved',
                            'accession': accession, 'components': measured,
                        }
            if (review_peripheral_context and 'NONWATER_CONTACT_IN_MAPPED_SITE' in reasons
                    and not has_altlocs and identity and complete_target and not missing
                    and len(hs) == len(structure) == 1 and experimental['method'] == 'X-RAY DIFFRACTION'
                    and not facts['covalent_site_links'] and not modified_site):
                sequence = entity['sequence_alignment']
                anchored = None
                if trace := sequence.get('native_end_evidence'):
                    first, last = sequence['native_ranges']['shared_holo']
                    anchored = {q: q + trace['offset'] for q in range(first, last+1)}
                elif identity_basis == 'SIFTS_CHAIN':
                    accession, = entity['common_uniprot']
                    anchored = corroborated_site_mapping(holo, hblock, block, obs, accession) or None
                measured = peripheral_nonpolymer_evidence(
                    hs, structure, hgeom, obs, facts, block, residue_mapping=anchored,
                    verify_steric_surfaces=True)
                if measured:
                    cleared = {component_key(row) for row in measured}
                    facts['noncompetitive_companions'].extend(measured)
                    facts['unresolved_nonwater_contacts'] = [
                        row for row in facts['unresolved_nonwater_contacts'] if component_key(row) not in cleared]
                    if not facts['unresolved_nonwater_contacts']:
                        reasons.remove('NONWATER_CONTACT_IN_MAPPED_SITE')
            site_status = ('OCCUPIED' if facts['occupied_subsites'] else
                           'INCOMPLETE' if missing or not complete_target else
                            'UNRESOLVED' if (not identity or altloc_pending
                               or facts['unresolved_nonwater_contacts'] or unresolved_metal
                               or facts['covalent_site_links'] or facts['zero_occupancy_nearby_components']
                               or modified_site) else
                           'OBSERVED_NO_COMPETING_OCCUPANCY')
            if ordinary_target and identity and facts['occupied_subsites']:
                if len(models) == 1:
                    status = 'SCIENTIFIC_EXCLUSION'
                    reasons.insert(0, 'OCCUPIED_MAPPED_SUBSITE')
                else:
                    status = 'REVIEW'
                    reasons.insert(0, 'OCCUPIED_IN_INSPECTED_MODEL_OTHER_MODELS_NOT_CHECKED')
            else:
                status = 'REVIEW' if reasons else 'SUPPORTED_RESEARCH_PAIR'
            obs['decision'] = {'status': status, 'reasons': reasons,
                               'identity_basis': identity_basis,
                               'unknown_holo_positions': missing, 'delivery_eligible': status == 'SUPPORTED_RESEARCH_PAIR',
                               'experimental_state': experimental['status'],
                               'site_observation': {'status': site_status, 'observed_model': obs['model'],
                                                    'assembly': obs['assembly'], 'instance': obs['instance'],
                                                    'unexamined_models': [m for m in models if m != obs['model']]}, **facts}
            if site_status != 'OCCUPIED':
                pending_experiment.append(obs['decision'])
            observations.append(obs)
    if (not coordinate_site and literature is not None and experimental['status'] in {'DEPOSITION_CONTEXT', 'NOT_ESTABLISHED'}
            and any(d['delivery_eligible'] for d in pending_experiment)):
        article = literature(experimental)
        experimental['literature'] = article
        if article.get('conflict'):
            experimental['status'] = 'CONFLICT'
        elif article.get('support'):
            experimental['status'] = 'EXPLICIT_UNBOUND'
            experimental['evidence'].append(article['support'])
    for decision in pending_experiment:
        decision['experimental_state'] = experimental['status']
        if coordinate_site:
            if decision['delivery_eligible']:
                decision['reasons'].append('OBSERVED_MAPPED_SITE_WITHOUT_RELATED_MODELLED_OCCUPANCY')
            continue
        if experimental.get('literature', {}).get('conflict'):
            decision['reasons'].append('EXPERIMENT_DOCUMENTED_ACTIVE_SITE_INHIBITION')
            decision.update(status='REVIEW', delivery_eligible=False)
        elif experimental['status'] not in {'EXPLICIT_UNBOUND', 'CONFLICT'}:
            decision['reasons'].append('EXPERIMENT_UNBOUND_NOT_ESTABLISHED')
            decision.update(status='REVIEW', delivery_eligible=False)
        elif not decision['reasons']:
            decision['reasons'].append('OBSERVED_MAPPED_SITE_WITHOUT_RELATED_MODELLED_OCCUPANCY')
    states = [o['decision']['status'] for o in observations]
    if 'SUPPORTED_RESEARCH_PAIR' in states:
        status = 'SUPPORTED_RESEARCH_PAIR'
    elif states and all(s == 'SCIENTIFIC_EXCLUSION' for s in states):
        status = 'SCIENTIFIC_EXCLUSION'
    elif states and all(s == 'TECHNICAL_GAP' for s in states):
        status = 'TECHNICAL_GAP'
    else:
        status = 'REVIEW'
    return {'rule': rule, 'status': status, 'candidate_experiment': experimental, 'holo_target_role': binding_role,
            'delivery_eligible': status == 'SUPPORTED_RESEARCH_PAIR',
            'candidate_model_scope': {'deposited': models, 'inspected': models[:1], 'unexamined': models[1:]},
            'observation_states': states,
            'scope': 'Specified positive-occupancy mapped site and deposited experimental assembly/model. '
                     'Each supported observation has its own assembly, model and receptor chain copy.'}
