"""Freeze a site-specific SIFTS/RCSB candidate list from Holo inputs. No pairing labels are read."""
import argparse
from collections import defaultdict
import hashlib
import json
from pathlib import Path

import gemmi
import requests

import apo_c_autopilot as auto
import apo_c_pilot as api
from apo_c_pair import reference_positions
from apo_c_site_run import site_name
from holo_archive_runtime import durable_json


PAIR_MODE = 'verify_same_deposited_construct_on_both_originals'


def single_span(mapping, label, entity, author, positions):
    rows = [m for m in mapping if m.get('struct_asym_id') == label and
            m.get('chain_id') == author and str(m.get('entity_id')) == str(entity)]
    if len(rows) != 1:
        return None
    row = rows[0]
    start, end = row['start']['residue_number'], row['end']['residue_number']
    first, last = row['unp_start'], row['unp_end']
    if not all(isinstance(n, int) and n > 0 for n in (start, end, first, last)):
        return None
    if end < start or end-start != last-first or not positions or not all(start <= p <= end for p in positions):
        return None
    return {p: first + p - start for p in positions}


def deposited_site(holo, prepared, mapped):
    block, _, _, site, deposited = prepared
    label = holo['binding_label']
    entities = {ent for lab, ent in block.find('_struct_asym.', ['id', 'entity_id']) if lab == label}
    authors = {v['author_chain'] for v in site.values()}
    if len(deposited) != 1 or len(entities) != 1 or len(authors) != 1:
        return None
    entity, author = entities.pop(), authors.pop()
    ref = reference_positions(block, deposited[0], author)
    positions = single_span(mapped, label, entity, author, set(site))
    if not positions or any(ref.get(p) != u for p, u in positions.items()):
        return None
    return dict(deposited_accession=deposited[0], label=label, entity=entity, author=author,
                site_positions=sorted(positions.items()), source_sha256=holo['source_sha256'])


def polymer_sequence(block, entity):
    # Preserve modified monomers. Reducing to one-letter codes can hide a difference.
    cat = block.get_mmcif_category('_entity_poly_seq.')
    rows = [(n, mon) for ent, n, mon in zip(cat.get('entity_id', []), cat.get('num', []),
            cat.get('mon_id', [])) if str(ent) == str(entity)]
    if not rows or any(not str(n).isdigit() for n, _ in rows):
        return ()
    rows = sorted((int(n), mon) for n, mon in rows)
    if [n for n, _ in rows] != list(range(1, len(rows) + 1)):
        return ()
    return tuple(mon for _, mon in rows)


def organism_id(block, entity):
    ids = set()
    for category, key in (('_entity_src_nat.', 'pdbx_ncbi_taxonomy_id'),
                          ('_entity_src_gen.', 'pdbx_gene_src_ncbi_taxonomy_id')):
        cat = block.get_mmcif_category(category)
        ids.update(str(v) for e, v in zip(cat.get('entity_id', []), cat.get(key, []))
                   if str(e) == str(entity) and str(v).isdecimal())
    return next(iter(ids)) if len(ids) == 1 else None


def taxonomy_species(run, taxon):
    body, receipt = api.cache_get(run, 'taxon/'+taxon, 'https://rest.uniprot.org/taxonomy/'+taxon+'.json')
    row = json.loads(body)
    if str(row.get('taxonId')) != taxon or not row.get('active'):
        return None, receipt
    species = {str(v['taxonId']) for v in [row, *row.get('lineage', [])] if v.get('rank') == 'species'}
    return (next(iter(species)) if len(species) == 1 else None), receipt


def deposited_copy_proof(run, prepared, hsite, block, entity, observation):
    from apo_c_union_triage import accessions
    hblock = prepared[0]
    acc = hsite['deposited_accession']
    ent = entity['entity_id']
    if accessions(block, ent) != [acc]:
        return None
    hseq = polymer_sequence(hblock, hsite['entity'])
    if not hseq or hseq != polymer_sequence(block, ent):
        return None
    chain = observation.get('author_chain')
    label = observation.get('label_asym')
    if not chain or not label or (label, str(ent)) not in {tuple(r) for r in block.find('_struct_asym.', ['id','entity_id'])}:
        return None
    schemes = {auth for lab, eid, auth in block.find('_pdbx_poly_seq_scheme.', ['asym_id','entity_id','pdb_strand_id'])
               if lab == label and eid == str(ent)}
    if schemes != {chain}:
        return None
    ref = reference_positions(block, acc, chain)
    residues = observation.get('mapped_site', [])
    expected = dict(hsite['site_positions'])
    if ({v['holo_label_seq'] for v in residues} != set(expected) or
            any(v['candidate_label_seq'] != v['holo_label_seq'] or
                ref.get(v['candidate_label_seq']) != expected[v['holo_label_seq']] for v in residues)):
        return None
    left, right = organism_id(hblock, hsite['entity']), organism_id(block, ent)
    if not left or not right:
        return None
    receipts = []
    if left != right:
        sp1, r1 = taxonomy_species(run, left)
        sp2, r2 = taxonomy_species(run, right)
        if not sp1 or sp1 != sp2:
            return None
        receipts = [r1, r2]
    return dict(deposited_accession=acc, holo_label=hsite['label'], candidate_label=label,
                candidate_entity=ent, author_chain=chain, organism_ids=[left,right], taxonomy_receipts=receipts,
                construct_length=len(hseq), monomer_sequence_sha256=hashlib.sha256(' '.join(hseq).encode()).hexdigest(),
                pocket_positions=hsite['site_positions'])


def freeze_route(run, case, sequence_if_at_most=None, *, verify_deposited_pair=False):
    pdb, sid = case['pdb'], case['id']
    if api.sha(Path(case['source_uri'])) != case['identity']['source_sha256']:
        raise ValueError('Holo original differs from frozen input')
    block = gemmi.cif.read(case['source_uri']).sole_block()
    methods = [gemmi.cif.as_string(v) for v in block.find_values('_exptl.method')]
    if methods != ['X-RAY DIFFRACTION']:
        return None, {'status': 'HOLO_EXPERIMENT_OUTSIDE_SCOPE', 'method': methods}
    archived = api.case_file(run, case)
    if archived.exists():
        saved = api.read_json(archived)
        if any(key in saved and saved[key] != value for key, value in
               (('pdb', pdb), ('sample', sid), ('system_id', sid))):
            raise ValueError('archived search belongs to another target')
        search = saved['sifts_rcsb']
        mapped, receipt = search['mappings'], search['sifts_info']
        if receipt['url'].split('?')[0].rsplit('/', 1)[-1].upper() != pdb:
            raise ValueError('SIFTS receipt belongs to another PDB')
    else:
        raw, receipt = api.uniprot_mappings(run, pdb)
        mapped = api.relevant_uniprot(case, raw)
        search = {'mappings': mapped, 'sifts_info': receipt, 'searches': []}
    if not mapped:
        return None, {'status': 'NO_TARGET_CHAIN_MAPPING'}
    holo, prepared = auto.prepare_holo(case)
    if prepared is None:
        return None, {'status': 'TARGET_OUTSIDE_SINGLE_CHAIN_SCOPE'}
    deposited = set(prepared[4])
    common = set(mapped) & deposited
    if len(mapped) != 1 and len(common) != 1:
        return None, {'status': 'UNRESOLVED_TARGET_CHAIN_MAPPING'}
    accession = next(iter(common if len(common) == 1 else mapped))
    mode = 'deposited_accession'
    if accession not in deposited:
        if not deposited:
            return None, {'status': 'NO_DEPOSITED_UNIPROT'}
        body, info = api.cache_get(run, 'canonical/'+accession, 'https://rest.uniprot.org/uniprotkb/'+accession+'.json')
        u = json.loads(body)
        if u.get('primaryAccession') != accession:
            return None, {'status': 'CANONICAL_RECORD_MISMATCH'}
        if deposited <= set(u.get('secondaryAccessions', [])):
            mode = 'official_secondary_accession'
            (run/'identity').mkdir(exist_ok=True)
            durable_json(run/'identity'/(accession+'.json'), dict(primary=accession, secondary=u['secondaryAccessions'], receipt=info))
        elif verify_deposited_pair and len(mapped) == 1 and deposited_site(holo, prepared, mapped[accession]['mappings']):
            mode = PAIR_MODE
        else:
            return None, {'status': 'UNRESOLVED_TARGET_ALIAS', 'deposited': sorted(deposited), 'query_accession': accession}
    hits = next((v for v in search['searches'] if v['accession'] == accession), None)
    if hits is None:
        hits = api.rcsb(run, accession)
    ids = {x['identifier'].upper() for x in hits['hits']}
    if hits['accession'] != accession or hits['query']['query']['parameters'].get('value') != accession:
        raise ValueError('RCSB query belongs to another accession')
    if len(ids) != hits['total_count']:
        raise ValueError('incomplete accession query')
    self_ids = sorted(x for x in ids if x.split('_')[0] == pdb)
    primary = ids-set(self_ids)
    extra, sequence_query, supplement_error = set(), None, None
    if (sequence_if_at_most is not None and mode == 'deposited_accession' and len(mapped) == 1
            and len(deposited) == 1 and len({x.split('_')[0] for x in primary}) <= sequence_if_at_most):
        sequence = ''.join(prepared[2]); digest = hashlib.sha256(sequence.encode('ascii')).hexdigest()
        if set(sequence) <= set('ACDEFGHIKLMNPQRSTVWY') and deposited_site(holo, prepared, mapped[accession]['mappings']):
            node = {'type':'terminal', 'service':'sequence', 'parameters':{'sequence_type':'protein', 'value':sequence,
                    'identity_cutoff':1.0, 'evalue_cutoff':1}}
            try:
                result = api.rcsb_query(run, 'eq_'+digest, node)
            except (api.RcsbPageError, requests.RequestException) as error:
                supplement_error = str(error)
            else:
                extra = {x['identifier'].upper() for x in result['hits'] if x['identifier'].upper().split('_')[0] != pdb}-primary
                sequence_query = dict(sequence_sha256=digest, query=result['query'], pages=result['pages'], total=result['total_count'])
    entities = defaultdict(list)
    for identifier in sorted(primary | extra):
        entities[identifier.split('_')[0]].append(identifier)
    route = dict(system_id=sid, holo=pdb, accession=accession, basis='SIFTS_RCSB', identity_mode=mode,
                 sifts=receipt, mapping=mapped[accession], raw_entities=hits['total_count'], pages=hits['pages'],
                 query=hits['query'], self_entities=self_ids, entities=dict(entities),
                 sequence_supplement_entities=sorted(extra), sequence_supplement_query=sequence_query,
                 sequence_supplement_error=supplement_error)
    status = 'HAS_CANDIDATES' if entities else 'ZERO_CANDIDATES'
    if supplement_error:
        status = 'SUPPLEMENTAL_QUERY_INCOMPLETE'
    return route, dict(status=status, identity_mode=mode, sequence_supplement_error=supplement_error,
                       query_accession=accession, deposited_accessions=sorted(deposited), candidates=len(entities),
                       accession_entities=len(primary), supplemental_entities=len(extra))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('run',type=Path)
    parser.add_argument('--sequence-if-at-most',type=int,choices=[0,1], help='opt in to an exact RCSB sequence query for sparse accession lists')
    parser.add_argument('--verify-deposited-pair', action='store_true',
                        help='test discordant identifiers using both deposited constructs and the observed site')
    args=parser.parse_args(); root=args.run
    if (root/'site_inputs.json').exists() or (root/'sample.json').exists():
        parser.error('freeze routes in a new run directory with samples.json')
    samples=api.read_json(root/'samples.json'); wrapped=[]; outcomes={}
    if len({c['id'] for c in samples}) != len(samples):
        parser.error('duplicate site in samples.json')
    for case in samples:
        sid = case['id']
        try:
            route, note = freeze_route(root, case, args.sequence_if_at_most,
                                       verify_deposited_pair=args.verify_deposited_pair)
        except (api.RcsbPageError, requests.RequestException) as error:
            route, note = None, dict(status='TECHNICAL_QUERY_FAILURE', reason=str(error))
        outcomes[sid] = note
        if route is not None:
            folder = root/'queries'/site_name(sid)
            folder.mkdir(parents=True, exist_ok=True)
            durable_json(folder/'used.json', route)
            wrapped.append(dict(case=case,accession=route['accession']))
    durable_json(root/'discovery_outcomes.json',outcomes)
    durable_json(root/'sample.json',wrapped)


if __name__=='__main__':
    main()
