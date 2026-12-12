"""Freeze a site-specific SIFTS/RCSB candidate list from Holo inputs. No pairing labels are read."""
import argparse
from collections import defaultdict
import hashlib
import json
import re
from pathlib import Path

import gemmi
import requests

import apo_c_autopilot as auto
import apo_c_pilot as api
from apo_c_pair import reference_positions, revision, sequence_map
from apo_c_site_run import site_name
from holo_archive_runtime import durable_json


PAIR_MODE = 'verify_same_deposited_construct_on_both_originals'
DEPOSITED_SITE_MODE = 'verify_deposited_chain_when_sifts_mapping_is_missing'
EXACT_SITE_PROOF = 'same_fixed_construct_and_deposited_site_v1'
EXACT_SEQUENCE_SITE_MODE = 'verify_exact_deposited_sequence_and_organism_at_observed_site'


def site_mapping_segments(mapping, label, entity, author, positions):
    """Join compatible linear SIFTS segments on one exact deposited chain and accession."""
    wanted = set(positions)
    covered = {}
    for row in mapping:
        if (row.get("struct_asym_id"), row.get("chain_id"), str(row.get("entity_id"))) != (
                label, author, str(entity)):
            continue
        start, end = row["start"]["residue_number"], row["end"]["residue_number"]
        first, last = row["unp_start"], row["unp_end"]
        if not all(type(n) is int and n > 0 for n in (start, end, first, last)):
            continue
        part = {p for p in wanted if start <= p <= end}
        if not part:
            continue
        if end-start != last-first:
            return None
        for p in part:
            residue = first + p - start
            if p in covered and covered[p] != residue:
                return None
            covered[p] = residue
    ordered = sorted(covered)
    aligned = [covered[p] for p in ordered]
    if wanted and covered.keys() == wanted and all(a < b for a, b in zip(aligned, aligned[1:])):
        return covered
    return None



def deposited_site(holo, prepared, mapped):
    block, _, _, site, deposited = prepared
    label = holo['binding_label']
    entities = {ent for lab, ent in block.find('_struct_asym.', ['id', 'entity_id']) if lab == label}
    authors = {v['author_chain'] for v in site.values()}
    if len(deposited) != 1 or len(entities) != 1 or len(authors) != 1:
        return None
    entity, author = entities.pop(), authors.pop()
    ref = reference_positions(block, deposited[0], author)
    positions = site_mapping_segments(mapped, label, entity, author, site)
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


def composite_source_taxa(block, entity):
    """Return an unambiguous explicitly deposited composite gene source."""
    rows = []
    for category, key in (("_entity_src_nat.", "pdbx_ncbi_taxonomy_id"),
                          ("_entity_src_gen.", "pdbx_gene_src_ncbi_taxonomy_id"),
                          ("_pdbx_entity_src_syn.", "ncbi_taxonomy_id")):
        data = block.get_mmcif_category(category)
        for flag, raw in zip(data.get("entity_id", []), data.get(key, [])):
            if str(flag) != str(entity):
                continue
            value = str(raw or "").strip()
            if value in ("", ".", "?"):
                continue
            tokens = [v.strip() for v in value.split(",")]
            if not all(v.isascii() and v.isdecimal() and int(v) > 0 for v in tokens):
                return ()
            rows.append(tuple(sorted({int(v) for v in tokens})))
    return rows[0] if rows and len(rows[0]) > 1 and all(row == rows[0] for row in rows) else ()


def organism_id(block, entity):
    ids = set()
    for category, key in (('_entity_src_nat.', 'pdbx_ncbi_taxonomy_id'),
                          ('_entity_src_gen.', 'pdbx_gene_src_ncbi_taxonomy_id')):
        cat = block.get_mmcif_category(category)
        ids.update(str(v) for e, v in zip(cat.get('entity_id', []), cat.get(key, []))
                   if str(e) == str(entity) and str(v).isdecimal())
    return next(iter(ids)) if len(ids) == 1 else None


def composite_deposited_source_register(block, entity, length):
    """Require complete per-residue source spans for a chimeric construct."""
    register = {}
    for name, column in (("_entity_src_gen.", "pdbx_gene_src_ncbi_taxonomy_id"),
                         ("_entity_src_nat.", "pdbx_ncbi_taxonomy_id")):
        rows = block.find(name, ["entity_id", column, "pdbx_beg_seq_num", "pdbx_end_seq_num"])
        for e, taxon, begin, end in rows:
            if e != str(entity):
                continue
            if not all(v.isascii() and v.isdecimal() for v in (taxon, begin, end)):
                return None
            first, last = int(begin), int(end)
            if int(taxon) <= 0 or not 1 <= first <= last <= length:
                return None
            for pos in range(first, last + 1):
                if register.setdefault(pos, taxon) != taxon:
                    return None
    if len(register) != length or len(set(register.values())) < 2:
        return None
    return hashlib.sha256(" ".join(register[n] for n in range(1, length + 1)).encode()).hexdigest()


def fixed_deposited_chain_site(block, label, entity, author, positions, *, require_reference=True):
    """Anchor an observed pocket to one deposited UniProt span on the actual chain."""
    entities = {ent for lab, ent in block.find('_struct_asym.', ['id', 'entity_id']) if lab == label}
    authors = {chain for lab, ent, chain in block.find(
        '_pdbx_poly_seq_scheme.', ['asym_id', 'entity_id', 'pdb_strand_id'])
        if lab == label and ent == entity}
    if entities != {entity} or authors != {author}:
        return None
    if not require_reference:
        monomers, taxon = polymer_sequence(block, entity), organism_id(block, entity)
        wanted = sorted(positions)
        if not monomers or not wanted or not all(1 <= n <= len(monomers) for n in wanted):
            return None
        composite = composite_deposited_source_register(block, entity, len(monomers)) if taxon is None else None
        if taxon is None and composite is None:
            return None
        return dict(label=label,entity=entity,author=author,accession=None,taxon=taxon,
                    site_positions=[[n,None] for n in wanted],construct_length=len(monomers),
                    monomer_sha256=hashlib.sha256(" ".join(monomers).encode()).hexdigest(),
                    **({"composite_source_register_sha256": composite} if composite else {}))
    refs = block.get_mmcif_category('_struct_ref.')
    fields = ('id', 'entity_id', 'db_name', 'pdbx_db_accession')
    ref_rows = [(r, a) for r, e, db, a in zip(*(refs.get(k, ()) for k in fields))
                if e == entity and str(db).upper() in ('UNP', 'UNIPROT')]
    if len(ref_rows) != 1:
        return None
    ref_id, accession = ref_rows[0]
    if not isinstance(accession, str) or not re.fullmatch(r'[A-Z0-9]+(?:-[0-9]+)?', accession):
        return None
    isoforms = refs.get('pdbx_db_isoform', ())
    if isoforms:
        isoform_by_id = dict(zip(refs['id'], isoforms))
        if isoform_by_id.get(ref_id) not in (None, False, '', '.', '?', accession):
            return None
    fields = ('ref_id', 'pdbx_db_accession', 'pdbx_strand_id', 'seq_align_beg',
              'seq_align_end', 'db_align_beg', 'db_align_end')
    seq_rows = block.get_mmcif_category('_struct_ref_seq.')
    spans = {tuple(span) for ref, acc, chains, *span in zip(*(seq_rows.get(k, ()) for k in fields))
             if ref == ref_id and acc == accession and author in [x.strip() for x in str(chains).split(',')]}
    if len(spans) != 1 or not all(str(v).isdecimal() for v in next(iter(spans))):
        return None
    first, last, start, end = map(int, next(iter(spans)))
    monomers, taxon = polymer_sequence(block, entity), organism_id(block, entity)
    wanted = sorted(positions)
    if (not taxon or not monomers or not wanted or not 1 <= first <= last <= len(monomers)
            or not 1 <= start <= end or last-first != end-start
            or not all(first <= n <= last for n in wanted)):
        return None
    return dict(label=label, entity=entity, author=author, accession=accession, taxon=taxon,
                site_positions=[[n, n-first+start] for n in wanted],
                monomer_sha256=hashlib.sha256(' '.join(monomers).encode()).hexdigest(),
                construct_length=len(monomers))


def fixed_holo_chain_site(holo, prepared, *, require_reference=True):
    block, _, _, site, accessions = prepared
    label = holo['binding_label']
    entities = {ent for lab, ent in block.find('_struct_asym.', ['id', 'entity_id']) if lab == label}
    authors = {row['author_chain'] for row in site.values()}
    if len(entities) != 1 or len(authors) != 1 or (require_reference and len(accessions) != 1):
        return None
    identity = fixed_deposited_chain_site(block,label,next(iter(entities)),next(iter(authors)),site,
                                          require_reference=require_reference)
    if identity is None or (require_reference and identity['accession'] != accessions[0]):
        return None
    monomers = polymer_sequence(block, identity['entity'])
    if any(monomers[n-1] != row['component'] for n, row in site.items()):
        return None
    return identity


def exact_deposited_pair(holo_site, block, entity, observation, *, allow_other_accession, run=None,
                         cached_only=False):
    """Confirm a full construct, species and exact pocket on the candidate original."""
    if not holo_site:
        return None
    mapping = observation.get('mapped_site', [])
    positions = {n for n, _ in holo_site['site_positions']}
    if ({row['holo_label_seq'] for row in mapping} != positions or len(mapping) != len(positions)
            or any(row['candidate_label_seq'] != row['holo_label_seq'] for row in mapping)):
        return None
    candidate = fixed_deposited_chain_site(block, observation['label_asym'], str(entity),
                                           observation['author_chain'],positions,
                                           require_reference=holo_site['accession'] is not None)
    if candidate is None or candidate['monomer_sha256'] != holo_site['monomer_sha256']:
        return None
    if candidate['accession'] == holo_site['accession']:
        if candidate['site_positions'] != holo_site['site_positions']:
            return None
    elif not allow_other_accession:
        return None
    proof = {'basis': EXACT_SITE_PROOF, 'holo': holo_site, 'candidate': candidate}
    hregister = holo_site.get("composite_source_register_sha256")
    aregister = candidate.get("composite_source_register_sha256")
    if hregister or aregister:
        return proof if hregister == aregister else None
    if candidate['taxon'] != holo_site['taxon']:
        if run is None:
            return None
        species = matching_deposited_species(run, holo_site['taxon'], candidate['taxon'], cached_only=cached_only)
        if species is None:
            return None
        proof['shared_species'] = species
    return proof


def taxonomy_species(run, taxon):
    body, receipt = api.cache_get(run, 'taxon/'+taxon, 'https://rest.uniprot.org/taxonomy/'+taxon+'.json')
    row = json.loads(body)
    if str(row.get('taxonId')) != taxon or not row.get('active'):
        return None, receipt
    species = {str(v['taxonId']) for v in [row, *row.get('lineage', [])] if v.get('rank') == 'species'}
    return (next(iter(species)) if len(species) == 1 else None), receipt


def matching_deposited_species(run, left, right, *, cached_only=False):
    if cached_only and not all((run / 'http' / 'taxon' / f'{taxon}.json').is_file()
                               for taxon in (left, right)):
        return None
    a, left_receipt = taxonomy_species(run, left)
    b, right_receipt = taxonomy_species(run, right)
    if a is None or a != b:
        return None
    return {'taxon': a, 'receipts': [left_receipt, right_receipt]}


def deposited_copy_proof(run, prepared, hsite, block, entity, observation, *, cached_only=False):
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
        if cached_only and not all((run / 'http' / 'taxon' / f'{taxon}.json').is_file()
                                   for taxon in (left, right)):
            return None
        sp1, r1 = taxonomy_species(run, left)
        sp2, r2 = taxonomy_species(run, right)
        if not sp1 or sp1 != sp2:
            return None
        receipts = [r1, r2]
    return dict(deposited_accession=acc, holo_label=hsite['label'], candidate_label=label,
                candidate_entity=ent, author_chain=chain, organism_ids=[left,right], taxonomy_receipts=receipts,
                construct_length=len(hseq), monomer_sequence_sha256=hashlib.sha256(' '.join(hseq).encode()).hexdigest(),
                pocket_positions=[list(pair) for pair in hsite['site_positions']])


def holo_role_reviews(root, config):
    if not (expected := config.get("holo_role_review_sha256")):
        return {}
    payload = (root / "holo_role_review.json").read_bytes()
    if hashlib.sha256(payload).hexdigest() != expected:
        raise ValueError("Holo role review manifest differs from the frozen run")
    return json.loads(payload)


def bind_holo_review(holo, review):
    if review is not None:
        from apo_c_science import bind_reviewed_holo_role

        holo["reviewed_holo_role"] = bind_reviewed_holo_role(holo, review)


def ordinary_admission(case, catalog, review):
    """Use the standard coordinate rules for evidence that only depends on Holo."""
    import apo_c_science as science

    base = {"system_id": case["id"], "identity": case["identity"], "source_uri": case["source_uri"]}
    if len(case["identity"]["binding_instances"]) != 1:
        return None, dict(base, status="HOLO_SCIENCE_DEFERRED", reasons=["required_chain_count"])
    try:
        holo, prepared = auto.prepare_holo(case | auto.read_holo_role(catalog, case))
    except (OSError, ValueError, RuntimeError, KeyError, IndexError) as error:
        return None, dict(base, status="TECHNICAL_HOLO_ADMISSION", reasons=["fixed_holo_evidence_unreadable"],
                          error=str(error))
    block, structure = prepared[:2]
    methods = [gemmi.cif.as_string(v) for v in block.find_values("_exptl.method")]
    if methods != ["X-RAY DIFFRACTION"]:
        return None, dict(base, status="HOLO_EXPERIMENT_OUTSIDE_SCOPE", reasons=["experiment_method"],
                          methods=methods)
    bind_holo_review(holo, review)
    reasons = science.coordinate_target_blockers(holo)
    if len(structure) != 1:
        reasons.append("multiple_deposited_models")
    qc = ("coordinate_identity", "experimental_fidelity", "topology", "partner_scope_qc")
    reasons.extend("qc_" + key for key in qc if holo["qc"].get(key) != "PASS")
    role = science.coordinate_role_annotation(holo)
    if holo.get('role') not in ('PASS', 'REVIEW'):
        reasons.append('holo_role_outside_scope')
    for member in holo["target_members"]:
        atoms = member["observed_heavy_atoms"]
        if any(a["altloc"] for a in atoms) and not science.complete_altlocs(
                atoms, set(member["observed_heavy_atom_names"])):
            reasons.append("incomplete_target_altloc")
            break
    status = "HOLO_SCIENCE_DEFERRED" if reasons else "READY_FOR_DISCOVERY"
    if reasons:
        base["target_scope_evidence"] = {
            "source_sha256": case["identity"]["source_sha256"],
            "members": [{key: member[key] for key in ("instance", "label_asym", "author_chain",
                        "author_seq", "component", "ccd_heavy_atom_names", "observed_heavy_atom_names",
                        "missing_ccd_heavy_atom_names")} for member in holo["target_members"]],
            "external_covalent_connections": holo["external_covalent_connections"],
        }
    return (holo, prepared) if not reasons else None, dict(base, status=status, reasons=reasons,
        role_status=role['status'], holo_ligand_role=role['historic_role'],
        review_status=holo.get("reviewed_holo_role", {}).get("status"), methods=methods)


def freeze_route(run, case, sequence_if_at_most=None, *, verify_deposited_pair=False,
                 recover_deposited_site=False, prechecked=None):
    pdb, sid = case['pdb'], case['id']
    if prechecked is None:
        if api.sha(Path(case['source_uri'])) != case['identity']['source_sha256']:
            raise ValueError('Holo original differs from frozen input')
        block = gemmi.cif.read(case['source_uri']).sole_block()
    else:
        _, prepared = prechecked
        block = prepared[0]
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
        raw, receipt = api.holo_uniprot_mappings(run, case)
        mapped = api.relevant_uniprot(case, raw)
        search = {'mappings': mapped, 'sifts_info': receipt, 'searches': []}
    if not mapped and not recover_deposited_site:
        return None, {'status': 'NO_TARGET_CHAIN_MAPPING'}
    holo, prepared = prechecked if prechecked is not None else auto.prepare_holo(case)
    if prepared is None:
        return None, {'status': 'TARGET_OUTSIDE_SINGLE_CHAIN_SCOPE'}
    deposited = set(prepared[4])
    common = set(mapped) & deposited
    fixed_site = fixed_holo_chain_site(holo, prepared) if recover_deposited_site else None
    if not mapped:
        if fixed_site is None:
            return None, {'status': 'NO_TARGET_CHAIN_MAPPING'}
        accession = fixed_site['accession']
        mode = DEPOSITED_SITE_MODE
    else:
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
                 sifts=receipt, mapping=mapped.get(accession, {'mappings': []}),
                 raw_entities=hits['total_count'], pages=hits['pages'],
                 query=hits['query'], self_entities=self_ids, entities=dict(entities),
                 sequence_supplement_entities=sorted(extra), sequence_supplement_query=sequence_query,
                 sequence_supplement_error=supplement_error)
    if mode == DEPOSITED_SITE_MODE or (extra and fixed_site is not None):
        route['fixed_deposited_site'] = fixed_site
    status = 'HAS_CANDIDATES' if entities else 'ZERO_CANDIDATES'
    if supplement_error:
        status = 'SUPPLEMENTAL_QUERY_INCOMPLETE'
    return route, dict(status=status, identity_mode=mode, sequence_supplement_error=supplement_error,
                       query_accession=accession, deposited_accessions=sorted(deposited), candidates=len(entities),
                       accession_entities=len(primary), supplemental_entities=len(extra))


def exact_deposited_sequence_query(run, sequence):
    """The existing exact-sequence RCSB proposal search, shared by site types."""
    if not sequence or not set(sequence) <= set("ACDEFGHIKLMNPQRSTVWY"):
        raise ValueError("exact search requires an unambiguous deposited protein sequence")
    seq_sha=hashlib.sha256(sequence.encode()).hexdigest()
    node = {"type":"terminal","service":"sequence","parameters":{
        "sequence_type":"protein","value":sequence,"identity_cutoff":1.0,"evalue_cutoff":1}}
    return api.rcsb_query(run,"eq_"+seq_sha,node)


def freeze_exact_site_sequence(run,case):
    """A search fallback where both fixed structures must prove exact sequence and organism."""
    holo,prepared = auto.prepare_holo(case)
    if prepared is None:
        return None,{"status":"TARGET_OUTSIDE_SINGLE_CHAIN_SCOPE"}
    block = prepared[0]
    if [gemmi.cif.as_string(m) for m in block.find_values("_exptl.method")] != ["X-RAY DIFFRACTION"]:
        return None,{"status":"HOLO_EXPERIMENT_OUTSIDE_SCOPE"}
    anchored = fixed_holo_chain_site(holo,prepared,require_reference=False)
    sequence = "".join(prepared[2])
    amino_acids = set("ACDEFGHIKLMNPQRSTVWY")
    if anchored and sequence and not set(sequence) <= amino_acids:
        from apo_c_standard_discovery import canonical_sequences

        canonical = canonical_sequences(block).get(anchored["entity"], "")
        # The deposited canonical sequence proposes candidates only. Both
        # original complete monomer lists are still compared in readback.
        if (len(canonical) == len(sequence) and set(canonical) <= amino_acids
                and all(n == "X" or n == c for n, c in zip(sequence, canonical))):
            sequence = canonical
    if anchored is None or not sequence or not set(sequence) <= amino_acids:
        return None,{"status":"EXACT_SEQUENCE_TARGET_IDENTITY_UNRESOLVED"}
    result=exact_deposited_sequence_query(run,sequence)
    entities=defaultdict(list)
    for hit in sorted({x["identifier"].upper() for x in result["hits"]}):
        pdb=hit.split("_")[0]
        if pdb!=case["pdb"]:
            entities[pdb].append(hit)
    extra=sorted(e for entries in entities.values() for e in entries)
    return dict(system_id=case["id"],holo=case["pdb"],accession="EXACT_DEPOSITED_SEQUENCE",
                identity_mode=EXACT_SEQUENCE_SITE_MODE,fixed_deposited_site=anchored,
                entities=dict(entities),mapping={"mappings":[]},sequence_supplement_entities=extra,
                query=result["query"],pages=result["pages"],raw_entities=result["total_count"]), {
                    "status":"HAS_CANDIDATES" if entities else "ZERO_CANDIDATES",
                    "identity_mode":EXACT_SEQUENCE_SITE_MODE,"candidates":len(entities)}

def accession_entity_basis(route, entity):
    if entity in route.get("sequence_supplement_entities", ()):
        return "accession_sequence_supplement"
    mode = route["identity_mode"]
    if mode == DEPOSITED_SITE_MODE:
        return "fixed_deposited_register"
    return "same_deposited_construct" if mode == PAIR_MODE else "accession"


def annotate_entity_routes(primary, alternate):
    """Keep the two complete query responses and bind evidence to the entities they proposed."""
    route = dict(primary if primary is not None else alternate)
    entities = defaultdict(set)
    paths = defaultdict(list)
    if primary:
        for pdb, hits in primary["entities"].items():
            entities[pdb].update(hits)
            for entity in hits:
                paths[entity].append(accession_entity_basis(primary,entity))
    if alternate:
        if primary and (primary["system_id"],primary["holo"]) != (alternate["system_id"],alternate["holo"]):
            raise ValueError("sequence query belongs to another Holo")
        for pdb,hits in alternate["entities"].items():
            entities[pdb].update(hits)
            for entity in hits:
                paths[entity].append("exact_deposited_sequence")
        if primary:
            route["exact_sequence_route"] = alternate
            route["accession_route_entities"] = primary["entities"]
    for pdb,hits in entities.items():
        if any(not re.fullmatch(rf"{pdb}_[1-9][0-9]*", entity) for entity in hits):
            raise ValueError("proposal does not name an entity of the registered candidate PDB")
    route["entities"] = {pdb:sorted(hits) for pdb,hits in sorted(entities.items())}
    route["entity_route_basis"] = {entity: paths[entity] for entity in sorted(paths)}
    return route


def entity_route_basis(route, pdb, entity):
    key = f"{pdb}_{entity}"
    if key not in route["entities"].get(pdb, ()):
        raise ValueError("candidate entity outside the frozen search relation")
    basis = route["entity_route_basis"][key]
    exact_only = route["identity_mode"] == EXACT_SEQUENCE_SITE_MODE
    exact = route if exact_only else route.get("exact_sequence_route")
    accession = {} if exact_only else route.get("accession_route_entities", route["entities"])
    expected = []
    if key in accession.get(pdb, ()):
        expected.append(accession_entity_basis(route,key))
    if exact and key in exact["entities"].get(pdb, ()):
        expected.append("exact_deposited_sequence")
    if not expected or basis != expected:
        raise ValueError("entity identity routes differ from the frozen responses")
    return basis


def routed_entity_proof(root, route, holo, prepared, block, pdb, entity, observation, *, cached_only=False):
    bases = entity_route_basis(route, pdb, entity["entity_id"])
    proof = None
    chosen = None
    for basis in bases:
        if basis == "accession":
            break
        if basis == "same_deposited_construct":
            hsite = deposited_site(holo, prepared, route["mapping"]["mappings"])
            if hsite:
                proof = deposited_copy_proof(root, prepared, hsite, block, entity, observation,
                                             cached_only=cached_only)
        elif basis in ("fixed_deposited_register", "accession_sequence_supplement", "exact_deposited_sequence"):
            if basis == "exact_deposited_sequence":
                fixed = holo.get("exact_sequence_site_discovery")
            else:
                fixed = holo.get("fixed_site_discovery", {}).get("site")
            proof = exact_deposited_pair(fixed, block, entity["entity_id"], observation,
                                         allow_other_accession=basis != "fixed_deposited_register",
                                         run=root, cached_only=cached_only)
            if not proof and basis == "accession_sequence_supplement" and not fixed:
                hsite = deposited_site(holo, prepared, route["mapping"]["mappings"])
                if hsite:
                    proof = deposited_copy_proof(root, prepared, hsite, block, entity, observation,
                                                 cached_only=cached_only)
        else:
            raise ValueError("unknown frozen entity identity route")
        if proof:
            chosen = basis
            break
    return proof, {"entity":f"{pdb}_{entity['entity_id']}","bases":bases,"proof_route":chosen}


def fixed_construct_rank(holo, prepared, route, pdb, original):
    """Rank by a cheap fixed-original construct and site observation, without an Apo label."""
    if not original:
        return (0,0,0,0,0.0,0.0)
    path, _, _, pinned_revision = original
    block = gemmi.cif.read(path).sole_block()
    if revision(block,pdb)[0] != pinned_revision:
        raise ValueError("ranking original does not match the fixed revision")
    methods = [gemmi.cif.as_string(v) for v in block.find_values("_exptl.method")]
    if methods != ["X-RAY DIFFRACTION"]:
        return (0,0,0,0,0.0,0.0)
    from apo_c_union_triage import accessions
    hblock, _, _, site, hacc = prepared
    chain = holo["binding_label"]
    (hentity,) = {entity for label,entity in hblock.find("_struct_asym.",["id","entity_id"]) if label==chain}
    left = polymer_sequence(hblock,hentity)
    if not left:
        return (1,0,0,0,0.0,0.0)
    best = (1,0,0,0,0.0,0.0)
    for entity_key in route["entities"][pdb]:
        entity = entity_key.split("_",1)[1]
        right = polymer_sequence(block,entity)
        if not right:
            continue
        mapped, stats = sequence_map(left,right)
        exact = sum(mapped.get(i) and right[mapped[i]-1] == row["component"] or False for i,row in site.items())
        score = (1, int(exact==len(site)),int(bool(set(hacc)&set(accessions(block,entity)))),exact,
                 round(stats["identity_on_aligned_positions"],6),
                 round(min(stats["query_coverage"],stats["candidate_coverage"]),6))
        best = max(best,score)
    return best


def rank_ordinary_candidates(entities, scores=None):
    """Optional closed-source ranking. The default remains PDB order."""
    if scores is None:
        return sorted(entities)
    if set(scores)!=set(entities):
        raise ValueError("sort evidence must cover the complete untruncated candidate list")
    return sorted(entities,key=lambda pdb:(tuple(-x for x in scores[pdb]),pdb))


def ordinary_route(root, case, prechecked, *, sequence_if_at_most, verify_deposited_pair,
                   recover_deposited_site, recover_exact_sequence):
    route, note = freeze_route(root, case, sequence_if_at_most,
                              verify_deposited_pair=verify_deposited_pair,
                              recover_deposited_site=recover_deposited_site, prechecked=prechecked)
    gaps = {"NO_DEPOSITED_UNIPROT", "UNRESOLVED_TARGET_ALIAS", "NO_TARGET_CHAIN_MAPPING",
            "UNRESOLVED_TARGET_CHAIN_MAPPING"}
    alternate = None
    if recover_exact_sequence and (note["status"] in gaps
            or note.get("identity_mode") == PAIR_MODE and note.get("candidates", 0) <= 8):
        try:
            sequence, detail = freeze_exact_site_sequence(root, case)
        except (api.RcsbPageError, requests.RequestException) as error:
            if route is None:
                raise
            note.update(status="SUPPLEMENTAL_QUERY_INCOMPLETE",sequence_supplement_error=str(error))
        else:
            if sequence and sequence["entities"]:
                alternate = sequence
                note = (detail if route is None else note) | {
                    "prior_discovery_status": note["status"], "exact_sequence_status":detail["status"]}
            elif route is None:
                note = detail | {"prior_discovery_status": note["status"], "exact_sequence_status": detail["status"]}
            else:
                note["exact_sequence_status"] = detail["status"]
    if route or alternate:
        route = annotate_entity_routes(route, alternate)
        note.update(candidates=len(route["entities"]), identity_mode=route["identity_mode"])
        if route["entities"] and note["status"] == "ZERO_CANDIDATES":
            note["status"] = "HAS_CANDIDATES"
    return route, note


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('run',type=Path)
    parser.add_argument('--sequence-if-at-most', type=int,
                        help='opt in to an exact RCSB sequence query when the accession list has at most this many PDB entries')
    parser.add_argument('--recover-deposited-site', action='store_true',
                        help='verify missing SIFTS or exact-sequence alternatives against both fixed chain originals')
    parser.add_argument('--verify-deposited-pair', action='store_true',
                        help='test discordant identifiers using both deposited constructs and the observed site')
    parser.add_argument("--recover-exact-sequence-on-identity-gap",action="store_true")
    parser.add_argument("--precheck-ordinary-holo", action="store_true",
                        help="register exact ordinary Holo qualification before any candidate query")
    args=parser.parse_args(); root=args.run
    if args.sequence_if_at_most is not None and args.sequence_if_at_most < 0:
        parser.error('--sequence-if-at-most cannot be negative')
    if (root/'site_inputs.json').exists() or (root/'sample.json').exists():
        parser.error('freeze routes in a new run directory with samples.json')
    samples=api.read_json(root/'samples.json'); wrapped=[]; outcomes={}
    if len({c['id'] for c in samples}) != len(samples):
        parser.error('duplicate site in samples.json')
    admission = {}
    if args.precheck_ordinary_holo:
        config = api.read_json(root / "run.json")
        reviews = holo_role_reviews(root, config)
    for case in samples:
        sid = case['id']
        prechecked = None
        if args.precheck_ordinary_holo:
            prechecked, row = ordinary_admission(case, config["catalog"], reviews.get(sid))
            admission[sid] = row
            if row["status"] != "READY_FOR_DISCOVERY":
                outcomes[sid] = {k: v for k, v in row.items() if k not in ("identity", "source_uri")}
                continue
        try:
            route, note = ordinary_route(root, case, prechecked,
                sequence_if_at_most=args.sequence_if_at_most, verify_deposited_pair=args.verify_deposited_pair,
                recover_deposited_site=args.recover_deposited_site,
                recover_exact_sequence=args.recover_exact_sequence_on_identity_gap)
        except (api.RcsbPageError, requests.RequestException) as error:
            route, note = None, dict(status='TECHNICAL_QUERY_FAILURE', reason=str(error))
        outcomes[sid] = note
        if route is not None:
            folder = root/'queries'/site_name(sid)
            folder.mkdir(parents=True, exist_ok=True)
            durable_json(folder/'used.json', route)
            wrapped.append(dict(case=case,accession=route['accession']))
    if args.precheck_ordinary_holo:
        durable_json(root / "holo_admission.json", dict(
            catalog=config["catalog"], inputs_sha256=api.sha(root / "samples.json"),
            role_reviews_sha256=config.get("holo_role_review_sha256"), sites=admission))
    durable_json(root/'discovery_outcomes.json',outcomes)
    durable_json(root/'sample.json',wrapped)


if __name__=='__main__':
    main()
