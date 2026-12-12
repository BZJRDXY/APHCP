"""Measure and publish complete fixed-assembly Apo observations."""
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from itertools import product
from math import isclose
from time import monotonic, time
from pathlib import Path
import errno
import os
import tempfile

import gemmi
import numpy as np
import requests
from scipy.spatial import cKDTree

from apo_c_autopilot import read_holo_role
from apo_c_complex_pilot import (
    ALIGNED_REGISTER, COMPOSITE_SOURCE_EXACT, MULTI_ACCESSION_EXACT, anchored_multi_accession,
    holo_view, inspect_observation, open_original,
)
from apo_c_discovery_routes import exact_deposited_sequence_query, site_mapping_segments
from apo_c_holo_reference import check_reference_file, resolve_holo_reference
from apo_c_local_alignment import AUDIT, TRIAL, fit, max_shift, trial_ensemble
from apo_c_pair import align_coordinates, ca, deposited_native_end_scope, sequence_map, write_assembly
from apo_c_pilot import RcsbPageError, now, read_json, rcsb, sha, uniprot_mappings
from apo_c_science import compare_construct, compare_deposited_site_variant, complete_altlocs, component_key, end_segments_only
from apo_c_site_fetch import DeliveryGeometryRejected, publish_pair
from apo_c_site_guard import (
    NEIGHBORHOOD_VERSION, build_neighbor_index, cached_candidate_neighbors, candidate_neighborhood, steric_margin,
)
from apo_c_site_run import CompleteCandidateTimeout, complete_stop_epoch, digest, outside_xray_scope, site_path, writer_lock
from apo_c_target_scope import observed_target_view
from apo_c_standard_discovery import archive_candidates
from apo_c_triplet_regression import ccd_heavy_atoms, positive_heavy, residue_index
from apo_c_use_decisions import current_decisions, live_index
from apo_c_assembly_cache import shared_assembly
from holo_archive_runtime import durable_json, sync_path
from holo_source_mapping import assembly_instances


SCOPE = "complete_target_and_required_copies_v1"
EMPTY = "NO_COMPETING_NEIGHBORHOOD_OBSERVED"
LOCAL_CONSTRUCT_SCOPE = "observed_target_footprint_with_unresolved_assembly_interface_v1"
HOLD = "NEIGHBORHOOD_OVERLAP_UNRESOLVED"
OUT = "OBSERVED_COMPETING_NEIGHBORHOOD"
COMPLETE_READBACK_EVIDENCE_VERSION = "complete-site-projection-readback-v2"
READBACK_TOLERANCE_A = 0.0001


def candidate_deadline(seconds, stop_epoch=None):
    end = monotonic() + seconds
    if stop_epoch is not None:
        end = min(end, monotonic() + stop_epoch - time())

    def check():
        if monotonic() >= end:
            raise CompleteCandidateTimeout(CompleteCandidateTimeout.reason)
    return check


def online_candidate_deadline(root, *, delivery=False):
    policy = root / "online_policy.json"
    if policy.is_file():
        settings = read_json(policy)
        seconds = settings["options"].get("candidate_seconds")
        if seconds is not None:
            return candidate_deadline(seconds, None if delivery else complete_stop_epoch(root, settings))
    return None


@lru_cache(maxsize=16)
def holo_case(root, sid, *, allow_aligned_register=False):
    inputs = read_json(root/"complete_holo_inputs.json")
    case = inputs[sid]
    hi = case["identity"]
    block, structure, _ = open_original(case["source_uri"], hi["pdb_id"], hi["revision"], hi["source_sha256"])
    if hi["model_scope"] != [structure[0].num]:
        raise ValueError("Holo first model differs from the complete-system identity")
    view = holo_view(block, structure, structure[0], hi, allow_aligned_register=allow_aligned_register,
                     target_ccd=read_json(root/"run.json").get("target_ccd"))
    return case, block, structure, view


def aligned_register_enabled(root):
    enabled = read_json(root/"run.json").get("complete_aligned_register", False)
    if type(enabled) is not bool:
        raise ValueError("complete_aligned_register must be a Boolean")
    return enabled


def grouped_hits(query, query_pdb):
    groups = {}
    for hit in query["hits"]:
        entity=hit["identifier"].upper()
        pdb,_,_=entity.partition("_")
        if pdb!=query_pdb:
            groups.setdefault(pdb,[]).append(entity)
    return groups


def intersect_required_copies(copy_hits):
    if not copy_hits:
        return {}
    entries=set.intersection(*(set(group) for group in copy_hits.values()))
    return {p:sorted({x for side in copy_hits.values() for x in side[p]}) for p in sorted(entries)}


def candidate_order(copy_hits, entries):
    """Respect the weakest required sequence hit before aggregate rank and stable tie-break."""
    ranks = [{p:i for i,p in enumerate(group)} for group in copy_hits.values()]
    return sorted(entries,key=lambda p:(max(rank[p] for rank in ranks),sum(rank[p] for rank in ranks),p))


def discover_complete(root, sid, *, sequence_only=False):
    """Propose entries from every required side, using exact deposited sequence on accession gaps."""
    case, block, _, view = holo_case(root,sid,allow_aligned_register=aligned_register_enabled(root))
    run_config = read_json(root/"run.json")
    archived_index = run_config.get("archived_chain_index")
    query_pdb = case["identity"]["pdb_id"]
    mapping,receipt={},None
    if not sequence_only:
        try:
            if run_config.get("sifts_candidate_cache"):
                from apo_c_pilot import holo_uniprot_mappings
                mapping, receipt = holo_uniprot_mappings(root, case)
            else:
                mapping, receipt = uniprot_mappings(root, query_pdb)
        except (RuntimeError,requests.RequestException) as error:
            # Exact sequence may still complete this search. If it cannot, keep
            # the failed mapping distinct from an evidenced empty result.
            receipt={"technical_error":str(error)}
    anchors,gaps,queries={},{},{}
    accession_errors = {}
    query_failure = None
    accession_hits={}
    mixed_registers={}
    chains = {copy:view[1][copy] for copy,_,_ in case["identity"]["binding_instances"]}
    for copy,label,_ in case["identity"]["binding_instances"]:
        chain=chains[copy]
        wanted={n for k,n in view[5] if k==copy}
        mixed = anchored_multi_accession(chain, wanted) if chain is not None and not chain.accession else None
        if mixed:
            mixed_registers[copy]=mixed
        if sequence_only:
            continue
        if chain is None or not (chain.accession or mixed):
            gaps[copy]="deposited chain identity or accession is unresolved"
            continue
        accession,deposited=mixed or (chain.accession,chain.reference)
        segments=mapping.get(accession,{}).get("mappings",())
        register=site_mapping_segments(segments,label,chain.entity,chain.author,wanted)
        basis="compatible_segmented_sifts"
        if register is None:
            partial={r:deposited[r] for r in wanted if r in deposited}
            aligned=[partial[r] for r in sorted(partial)]
            covering=[row for row in segments if row.get("struct_asym_id")==label and row.get("chain_id")==chain.author
                      and str(row.get("entity_id"))==chain.entity]
            conflict=any(site_mapping_segments(covering,label,chain.entity,chain.author,{n})!={n:partial.get(n)}
                for n in wanted if any(type(row["start"]["residue_number"]) is int
                and type(row["end"]["residue_number"]) is int
                and row["start"]["residue_number"]<=n<=row["end"]["residue_number"] for row in covering))
            if wanted and partial.keys()==wanted and all(a<b for a,b in zip(aligned,aligned[1:])) and not conflict:
                register=partial
                basis="fixed_deposited_unique_observed_side"
            else:
                gaps[copy]="SIFTS/deposited evidence does not resolve every observed side position"
                continue
        elif any(p in deposited and deposited[p]!=n for p,n in register.items()):
            gaps[copy]="deposited reference and SIFTS disagree"
            continue
        anchors[copy]={"accession":accession,"site":sorted(register.items()),"basis":basis}
        if accession not in queries and accession not in accession_errors:
            try:
                queries[accession] = rcsb(root, accession)
            except (RcsbPageError, requests.RequestException) as error:
                if not archived_index:
                    raise
                accession_errors[accession] = str(error)
                query_failure = error
        if accession in queries:
            accession_hits[copy] = grouped_hits(queries[accession], query_pdb)

    entries=intersect_required_copies(accession_hits) if len(accession_hits)==len(chains) else {}
    primary_status=("REQUIRED_CHAIN_MAPPING_UNRESOLVED" if gaps else
                    "HAS_JOINT_CANDIDATES" if entries else "ZERO_JOINT_CANDIDATES")
    order=sorted(entries)
    sparse_homomer = (
        not sequence_only and 0 < len(entries) <= 12 and len(chains) > 1
        and all(chain and chain.accession and chain.taxon for chain in chains.values())
        and len({(chain.monomers, chain.taxon) for chain in chains.values()}) == 1
    )
    exact_attempts={}
    sequence_query_errors={}
    side_hits=accession_hits
    defer_sparse = sparse_homomer and read_json(root/"run.json").get("complete_defer_sparse_homomer", False)
    if not entries or mixed_registers or (sparse_homomer and not defer_sparse):
        primary_order = order
        side_hits={copy:{} for copy in chains}
        saved = {}
        for copy,chain in chains.items():
            if entries and not sparse_homomer and copy not in mixed_registers:
                side_hits[copy]=accession_hits.get(copy,{})
                continue
            if chain is None or not (chain.taxon or copy in mixed_registers) or len(chain.sequence)<40 or "X" in chain.sequence:
                sequence_query_errors[copy]="no unambiguous deposited sequence and organism for exact fallback"
                side_hits[copy]=accession_hits.get(copy,{})
                continue
            seq="".join(chain.sequence)
            if seq not in saved:
                try:
                    saved[seq]=exact_deposited_sequence_query(root,seq)
                except (RcsbPageError, requests.RequestException) as error:
                    if not entries and not archived_index:
                        raise
                    if not entries:
                        query_failure = error
                    saved[seq]=error
            query=saved[seq]
            if isinstance(query, Exception):
                sequence_query_errors[copy]=str(query)
                side_hits[copy]=accession_hits.get(copy,{})
                continue
            exact_attempts[copy]={"accession":chain.accession,"entity":chain.entity,"taxon":chain.taxon,
                                  **{k:v for k,v in query.items() if k!="hits"}}
            exact_hits=grouped_hits(query,query_pdb)
            fallback=accession_hits.get(copy,{})
            side_hits[copy]={p:sorted(set([*exact_hits.get(p,()),*fallback[p]])) if p in fallback
                             else exact_hits[p] for p in dict.fromkeys([*exact_hits,*fallback])}
        entries=intersect_required_copies(side_hits)
        order=candidate_order(side_hits,entries)
        if sparse_homomer:
            original=set(primary_order)
            order = primary_order + [pdb for pdb in order if pdb not in original]
    archived = False
    if not entries and not sequence_only and archived_index:
        entries, order = archive_candidates(archived_index, run_config["catalog"], block, chains, query_pdb)
        archived = bool(entries)
    if not entries and query_failure is not None:
        raise query_failure
    status=("HAS_JOINT_CANDIDATES" if entries else "REQUIRED_CHAIN_MAPPING_UNRESOLVED"
            if (sequence_only and sequence_query_errors) or any(copy in gaps for copy in sequence_query_errors)
            else "ZERO_JOINT_CANDIDATES")
    if not entries and isinstance(receipt,dict) and receipt.get("technical_error") and sequence_query_errors:
        raise requests.RequestException("mapping failed and exact sequence was unavailable for a necessary side")
    return dict(entities=entries,candidate_order=order,required_chain_register=anchors,
                **({"archived_chain_proposals": True} if archived else {}),
                required_chain_gaps=[{"copy":copy,"reason":why} for copy,why in gaps.items()],
                queries=[{k:v for k,v in q.items() if k!="hits"} for q in queries.values()],sifts_receipt=receipt,
                accession_only_status=primary_status,sequence_supplement=exact_attempts,
                **({"sparse_homomer_sequence_proposal": True} if sparse_homomer else {}),
                **({"sparse_homomer_supplement_deferred": True} if defer_sparse else {}),
                **({"accession_query_errors": accession_errors} if accession_errors else {}),
                sequence_query_errors=sequence_query_errors,proposals_by_required_copy={c:len(h) for c,h in side_hits.items()},
                status=status)



def footprint_anchors(hi, ci, observation):
    arrays = [], []
    for row in observation["site_residues"]:
        hk, ck = row["holo_instance"], row["candidate_instance"]
        i, j = row["holo_label_seq"], row["candidate_label_seq"]
        h = residue_index(hi[hk][2]).get(i)
        c = residue_index(ci[ck][2]).get(j)
        if h is None or c is None:
            return None
        hp, cp = ca(h[1],hi[hk][0]),ca(c[1],ci[ck][0])
        if hp is None or cp is None:
            return None
        arrays[0].append(hp)
        arrays[1].append(cp)
    h,c=map(np.asarray, arrays)
    if len(h)<3 or min(np.linalg.matrix_rank(a-a.mean(axis=0)) for a in (h,c))<2:
        return None
    return h,c


def placements(points, h, c, independent):
    if independent:
        fit = gemmi.superpose_positions([gemmi.Position(*p) for p in c],[gemmi.Position(*p) for p in h])
        full = np.array([tuple(fit.transform.apply(gemmi.Position(*p))) for p in points])
    else:
        rot, trans, _ = align_coordinates(h,c)
        full = points@rot+trans
    variants = []
    for drop in sorted({0,len(h)//2,len(h)-1}) if len(h)>3 else ():
        keep = np.arange(len(h))!=drop
        if min(np.linalg.matrix_rank(a[keep]-a[keep].mean(axis=0)) for a in (h,c))<2:
            continue
        rot, trans, err = align_coordinates(h[keep],c[keep])
        if np.isfinite(err) and err <= 1.5:
            variants.append(points@rot+trans)
    return full, variants


def assembly_residue_index(copies, check_deadline):
    """Index observed and zero-occupancy heavy atoms in actual Assembly coordinates."""
    residues, coordinates, owners = [], [], []
    for key, (operator, _, members) in copies.items():
        if check_deadline is not None:
            check_deadline()
        for author, residue in members:
            if residue.is_water():
                continue
            observed = positive_heavy(residue, operator)
            zero = [a for a in residue if a.occ <= 0 and not a.element.is_hydrogen]
            zero_xyz = [tuple(operator.transform.apply(a.pos)) for a in zero]
            if not observed and not zero_xyz:
                continue
            xyz = [a["xyz"] for a in observed] + zero_xyz
            owners.extend([len(residues)] * len(xyz))
            coordinates.extend(xyz)
            residues.append((key, author, residue, observed, zero, zero_xyz))
    points = np.asarray(coordinates, dtype=float).reshape(-1, 3)
    # Nonfinite experimental coordinates take the original path and its ordinary error handling.
    if not np.isfinite(points).all():
        return None
    return cKDTree(points), np.asarray(owners, dtype=np.int64), residues


def nearby_assembly_residues(index, probes):
    tree, owners, residues = index
    # The exact per-residue tests below still apply their original cutoffs.
    hits = tree.query_ball_point(probes, 6.00000001)
    rows = {int(owners[atom]) for group in hits for atom in group}
    return (residues[i] for i in sorted(rows))


def partner_clearance(structure, copies, model, assignment, projections, elements, *,
                      retain_components=False, residue_index=None):
    """Check all observed nonwater atoms outside the selected receptor copies."""
    selected = set(dict(assignment).values())
    minimum = None
    nearby = []
    all_targets = cKDTree(np.concatenate(projections))
    per_projection = None
    zero_contacts = []
    component_clearance = []
    def scan_residues():
        for key, (operator, _, residues) in copies.items():
            for author, residue in residues:
                if residue.is_water() or (key in selected and residue.entity_type==gemmi.EntityType.Polymer):
                    continue
                atoms = positive_heavy(residue,operator)
                zero_atoms = [a for a in residue if a.occ <= 0 and not a.element.is_hydrogen]
                zero_xyz = [tuple(operator.transform.apply(a.pos)) for a in zero_atoms]
                yield key, author, residue, atoms, zero_atoms, zero_xyz

    residues = scan_residues() if residue_index is None else nearby_assembly_residues(
        residue_index, all_targets.data)
    for key, author, residue, atoms, zero_atoms, zero_xyz in residues:
        if key in selected and residue.entity_type == gemmi.EntityType.Polymer:
            continue
        if zero_xyz:
            near_zero = all_targets.query(zero_xyz)[0] <= 3.5
            if any(near_zero):
                nearby.append((key,author,str(residue.seqid),residue.name,"ZERO_OCCUPANCY"))
                if per_projection is None:
                    per_projection = [cKDTree(points) for points in projections]
                for atom, xyz, match in zip(zero_atoms, zero_xyz, near_zero, strict=True):
                    if not match:
                        continue
                    hits = []
                    for index, tree in enumerate(per_projection):
                        distance = float(tree.query(xyz)[0])
                        if distance <= 3.5:
                            hits.append({"projection_index": index, "distance_A": distance})
                    zero_contacts.append({
                        "copy": key, "author_chain": author, "residue": str(residue.seqid),
                        "component": residue.name, "atom": atom.name, "altloc": atom.altloc,
                        "occupancy": atom.occ, "xyz": list(xyz), "projection_hits": hits,
                    })
        xyz = [x["xyz"] for x in atoms]
        if not xyz:
            continue
        center_distance = float(min(all_targets.query(xyz)[0]))
        if center_distance > 6:
            continue
        radii = [x["element"] for x in atoms]
        margins = [steric_margin(pts,elements,xyz,radii) for pts in projections]
        if any(x is None for x in margins):
            nearby.append((key,author,str(residue.seqid),residue.name,"UNKNOWN_ATOMIC_SURFACE"))
            continue
        low=min(margins)
        minimum=low if minimum is None else min(minimum,low)
        if low < 0:
            nearby.append((key,author,str(residue.seqid),residue.name, [round(x,4) for x in margins]))
            if retain_components:
                component_clearance.append({
                    "copy": key, "author_chain": author, "residue": str(residue.seqid),
                    "component": residue.name, "entity_type": residue.entity_type.name,
                    "minimum_center_distance_A": round(center_distance, 4),
                    "minimum_surface_margin_A": round(low, 4),
                })
    return {"status": EMPTY if not nearby else HOLD, "surface_margin_A":minimum,
            "unresolved_assembly_contacts":nearby, "zero_occupancy_contacts":zero_contacts, "model":model,
            **({"component_clearance": component_clearance} if component_clearance else {})}


def compatible_receptor_anchors(hi, ci, measured, *, maximum=32):
    """Use Cartesian local alternatives conservatively; labels across chains are not synchronized."""
    rows = []
    count = 1
    for pair in measured["site_residues"]:
        observed = []
        inventories = []
        for side,copies in (("holo",hi),("candidate",ci)):
            op,_,members = copies[pair[side+"_instance"]]
            residue = residue_index(members).get(pair[side+"_label_seq"])
            if residue is None:
                return None,"MISSING_REQUIRED_CONFORMER_RESIDUE"
            atoms=positive_heavy(residue[1],op)
            inventories.append(atoms)
            observed.append(sorted({tuple(a["xyz"]) for a in atoms if a["name"]=="CA"}))
        required={a["name"] for a in inventories[0]}
        if (not all(observed) or any(not complete_altlocs(atoms,required) for atoms in inventories)):
            return None,"INCOMPLETE_REQUIRED_CONFORMER_ATOMS"
        states=list(product(*observed))
        count *= len(states)
        if count>maximum:
            return None,"RECEPTOR_CONFORMER_BUDGET"
        rows.append(states)
    return [tuple(map(np.asarray,zip(*rows))) for rows in product(*rows)],None


def mapped_local_shell(hi, ci, measured):
    """Supply observed neighboring backbone for sparse sides on the same mapped segment."""
    result = []
    for reg in measured["joint_chain_register"]:
        h, c = reg["holo_copy"], reg["candidate_copy"]
        pocket = {r["holo_label_seq"]: r["candidate_label_seq"] for r in measured["site_residues"]
                  if r["holo_instance"] == h}
        if len(pocket) >= 4:
            continue
        ho, _, hrows = hi[h]
        co, _, crows = ci[c]
        hs, cs = residue_index(hrows), residue_index(crows)
        hseq, cseq = reg["holo_monomers"], reg["candidate_monomers"]
        mapping, _ = sequence_map(hseq, cseq)
        if any(mapping.get(i) != j for i, j in pocket.items()):
            continue

        def backbone(table, op, n):
            if n not in table:
                return None
            atoms = [a for a in positive_heavy(table[n][1], op) if a["name"] in ("N", "CA", "C")]
            if len(atoms) != 3 or {a["name"] for a in atoms} != {"N", "CA", "C"} or any(a["altloc"] for a in atoms):
                return None
            return {a["name"]: np.asarray(a["xyz"]) for a in atoms}

        def contiguous(first, last, other_first):
            pairs = [(i, other_first + i - first) for i in range(first, last + 1)]
            if any(mapping.get(i) != j or hseq[i-1] != cseq[j-1] for i, j in pairs):
                return None
            hpath = [backbone(hs, ho, i) for i, _ in pairs]
            cpath = [backbone(cs, co, j) for _, j in pairs]
            for path in (hpath, cpath):
                if (not all(path) or any(not 0 < np.linalg.norm(a["C"]-b["N"]) <= 1.9
                                         for a, b in zip(path, path[1:]))):
                    return None
            return hpath, cpath

        selected = {}
        for i, j in pocket.items():
            for step in (-2, -1, 1, 2):
                m, q = i + step, j + step
                if m in pocket or m in selected or m not in mapping or mapping[m] != q:
                    continue
                first, last = sorted((i, m))
                paths = contiguous(first, last, min(j, q))
                if paths is None:
                    continue
                hp, cp = paths
                offset = -1 if step > 0 else 0
                # Both sides provide a continuous observed peptide path to the contact.
                selected[m] = {"holo_instance": h, "candidate_instance": c,
                               "holo_label_seq": m, "candidate_label_seq": q,
                               "holo_xyz": hp[offset]["CA"], "candidate_xyz": cp[offset]["CA"]}
        result.extend(selected[i] for i in sorted(selected))
    return result


def unobserved_terminal_context(n,index,op,unchanged_positions,missing_terminal,monomers,pocket,partners):
    """A contour bound for an unresolved terminal residue without supplying its coordinates."""
    if n not in missing_terminal or not end_segments_only(missing_terminal,len(monomers)):
        return None
    candidates=[(abs(i-n),i) for i in unchanged_positions if i in index and ca(index[i][1],op) is not None]
    if not candidates:
        return None
    steps,anchor=min(candidates)
    if not 1<=steps<=3:
        return None
    start,end=sorted((n,anchor))
    if not all(gemmi.find_tabulated_residue(monomers[i-1]).is_amino_acid()
               and monomers[i-1] in {"ALA","ARG","ASN","ASP","CYS","GLN","GLU","GLY","HIS","ILE",
                                      "LEU","LYS","MET","PHE","PRO","SER","THR","TRP","TYR","VAL"}
               for i in range(start,end+1)):
        return None
    residue=index[anchor][1]
    anchors=[a["xyz"] for a in positive_heavy(residue,op) if a["name"]=="CA" and not a["altloc"]]
    if len(anchors)!=1:
        return None
    # The backbone contour uses all three covalent segments between adjacent
    # alpha carbons. Ten angstroms conservatively covers standard side chains.
    reach=4.6*steps+10
    pocket_distance=float(pocket.query(anchors[0])[0])
    interface_distance=float(partners.query(anchors[0])[0]) if partners is not None else None
    limit=dict(anchor_position=anchor,chain_steps=steps,contour_bound_A=round(reach,2),
               observed_site_distance_A=round(pocket_distance,4),
               assembly_partner_distance_A=round(interface_distance,4) if interface_distance is not None else None)
    if pocket_distance<=reach+6 or (interface_distance is not None and interface_distance<=reach+4):
        return limit | {"status":"TERMINAL_ENVELOPE_REACHES_SITE_OR_ASSEMBLY_PARTNER"}
    return limit | {"status":"TERMINAL_ENVELOPE_SEPARATE_FROM_SITE_AND_ASSEMBLY_PARTNERS"}



def terminal_anchor_xyz(index, op, envelope):
    anchor, = [a["xyz"] for a in positive_heavy(index[envelope["anchor_position"]][1], op)
               if a["name"] == "CA" and not a["altloc"]]
    return anchor


def terminal_interface_footprint(index, op, envelope, selected, partner_atoms, protected):
    """Describe reachable interface atoms while keeping their functional effect unresolved."""
    if not envelope or envelope["observed_site_distance_A"] <= envelope["contour_bound_A"] + 6:
        return None
    origin = terminal_anchor_xyz(index, op, envelope)
    reach = envelope["contour_bound_A"]
    anchor_distance = float(protected.query(origin)[0])
    if anchor_distance <= reach + 6:
        return None
    partners = []
    for copy, atoms in sorted(partner_atoms.items()):
        if copy == selected:
            continue
        reachable = [(entity, xyz) for entity, xyz in atoms if np.linalg.norm(np.asarray(xyz)-origin) <= reach + 4]
        if not reachable:
            continue
        minimum = float(min(protected.query([xyz for _,xyz in reachable])[0]))
        if minimum <= 6:
            return None
        partners.append(dict(copy=copy, entities=sorted({entity for entity,_ in reachable}),
                             reachable_observed_heavy_atoms=len(reachable),
                             min_distance_to_target_site_or_support_A=round(minimum,4)))
    if not partners:
        return None
    return dict(anchor_min_distance_to_target_site_or_support_A=round(anchor_distance,4),
                contacted_partner_copies=partners, interface_effect="UNRESOLVED")


def construct_evidence(hb, cb, hs, cs, hi, ci, measured, blockers=None, *, local_target=None):
    """Reuse the ordinary changed-construct checks for each required side in the joint site."""
    if blockers is None:
        blockers=[]
    starting_blockers = len(blockers)

    def hold(reason,**data):
        blockers.append(dict(reason=reason,**data))

    groups=[]
    footprints={}
    local_targets={}
    for label, copies in (("holo",hi),("candidate",ci)):
        atoms=[]
        for row in measured["site_residues"]:
            operator,_,residues=copies[row[label+"_instance"]]
            residue=residue_index(residues).get(row[label+"_label_seq"])
            if residue is None:
                hold("CONSTRUCT_REQUIRED_RESIDUE_NOT_OBSERVED",side=label,observation=row)
                continue
            atoms.extend(a["xyz"] for a in positive_heavy(residue[1],operator))
        if not atoms:
            hold("CONSTRUCT_REQUIRED_SIDE_HAS_NO_ATOMS",side=label)
        else:
            footprints[label]=cKDTree(atoms)
            if local_target is not None:
                local_targets[label]=cKDTree([*atoms, *local_target[label]])
    if len(blockers) != starting_blockers:
        return None
    for reg in measured["joint_chain_register"]:
        chain_blockers = len(blockers)
        h,c=reg["holo_copy"],reg["candidate_copy"]
        if reg["construct_scope"]=="EXACT":
            groups.append(dict(holo_copy=h,candidate_copy=c,status="IDENTICAL"))
            continue
        ho,hl,hr=hi[h]
        co,cl,cr=ci[c]
        hres,cres=residue_index(hr),residue_index(cr)
        hseq,cseq=reg["holo_monomers"],reg["candidate_monomers"]
        mapping,alignment=sequence_map(hseq,cseq)
        site=[r for r in measured["site_residues"] if r["holo_instance"]==h]
        if any(mapping.get(r["holo_label_seq"])!=r["candidate_label_seq"] for r in site):
            hold("CONSTRUCT_SITE_REGISTER_DISAGREES_WITH_ALIGNMENT",holo_copy=h,candidate_copy=c)
            continue
        left,right=set(alignment["unaligned_holo_positions"]),set(alignment["unaligned_candidate_positions"])
        for change in alignment["mismatches"]:
            left.add(change["holo_label_seq"])
            right.add(change["candidate_label_seq"])
        terminal_proof=[]
        terminal_registers = {}
        homologous={i:j for i,j in mapping.items() if hseq[i-1]==cseq[j-1]}
        for label,index,op,positions,copies,selected,monomers,common in (
                ("holo",hres,ho,left,hi,h,hseq,homologous),
                ("candidate",cres,co,right,ci,c,cseq,homologous.values())):
            partner_tree = None
            partners_checked = False
            partner_atoms = {}
            for n in sorted(positions):
                xyz=[a["xyz"] for a in positive_heavy(index[n][1],op)] if n in index else []
                if not xyz:
                    if not partners_checked:
                        partner_atoms = {
                            copy: [(str(residue.entity_id),a["xyz"]) for _,residue in rows
                                   if residue.entity_type==gemmi.EntityType.Polymer
                                   for a in positive_heavy(residue,operator)]
                            for copy,(operator,_,rows) in copies.items() if copy!=selected
                        }
                        neighbors = [xyz for atoms in partner_atoms.values() for _,xyz in atoms]
                        partner_tree = cKDTree(neighbors) if neighbors else None
                        partners_checked = True
                    envelope=unobserved_terminal_context(n,index,op,common,alignment[f"unaligned_{label}_positions"],
                                    monomers,footprints[label],partner_tree)
                    finding=dict(side=label,position=n,holo_copy=h,candidate_copy=c,terminal_envelope=envelope)
                    if label not in terminal_registers:
                        field = "holo_author_chain" if label == "holo" else "candidate_author_chain"
                        author = {r.get(field) for r in site}
                        block = hb if label == "holo" else cb
                        terminal_registers[label] = (deposited_native_end_scope(
                            block, reg.get("accession"), next(iter(author)), len(monomers))
                            if len(author) == 1 and None not in author and reg.get("accession") else None)
                    native = terminal_registers[label]
                    visible = sorted(index)
                    if native and visible and (n < visible[0] or n > visible[-1]):
                        left_native, right_native = native["native"]
                        finding["deposited_terminal_identity"] = {
                            "kind": ("EXPRESSION_TAG" if n in native["expression_tags"] else "NATIVE_TERMINUS"),
                            "reference_position": (native["reference"][0] + n - left_native
                                                   if left_native <= n <= right_native else None),
                            "observed_label_range": [visible[0], visible[-1]],
                        }
                    if envelope and envelope["status"]=="TERMINAL_ENVELOPE_SEPARATE_FROM_SITE_AND_ASSEMBLY_PARTNERS":
                        terminal_proof.append(finding)
                        if (local_target is not None and local_targets[label].query(
                                terminal_anchor_xyz(index,op,envelope))[0] <= envelope["contour_bound_A"]+6):
                            hold("CONSTRUCT_TERMINAL_ENVELOPE_REACHES_LOCAL_TARGET_OR_SUPPORT",**finding)
                    elif local_target is not None and (context := terminal_interface_footprint(
                            index,op,envelope,selected,partner_atoms,local_targets[label])):
                        terminal_proof.append(finding | {"limited_interface_context":context})
                    else:
                        hold("CONSTRUCT_UNOBSERVED_DIFFERENCE_SCOPE_UNRESOLVED",**finding)
                    continue
                protected = local_targets[label] if local_target is not None else footprints[label]
                d=float(min(protected.query(xyz)[0]))
                if d<=6:
                    hold("CONSTRUCT_DIFFERENCE_CONTACTS_REQUIRED_SITE_SUPPORT",side=label,
                         position=n,distance_A=round(d,4),holo_copy=h,candidate_copy=c)
        if len(blockers) != chain_blockers:
            continue
        positions=[r["holo_label_seq"] for r in site]
        xyz=[a["xyz"] for r in site for a in positive_heavy(cres[r["candidate_label_seq"]][1],co)]
        alignment["native_ranges"]={"basis":"fixed_deposited_joint_chain_correspondence"}
        alignment["expression_tag_positions"]={}
        check=compare_construct(alignment,hres,ho,positions,cres,co,xyz,
                                {"holo":(hi,h),"candidate":(ci,c)})
        if check["status"]=="UNRESOLVED":
            comparison=check
            author={r["candidate_author_chain"] for r in site}
            if len(author)!=1:
                hold("CONSTRUCT_CANDIDATE_AUTHOR_CHAIN_NOT_UNIQUE",holo_copy=h,candidate_copy=c)
                continue
            adapted=dict(assembly=measured["candidate_assembly"],instance=c,author_chain=next(iter(author)),
                         mapped_site=[r|{"same_residue_component":r["holo_component"]==r["candidate_component"]} for r in site])
            holo={"binding_instance":h,"identity":{"assembly":measured["holo_assembly"]}}
            ent={"common_uniprot":[reg["accession"]],"sequence_alignment":alignment}
            check=compare_deposited_site_variant(holo,hb,cb,hs,cs,ent,adapted,check)
        if not check:
            hold("CONSTRUCT_INTERFACE_OR_DEPOSITED_VARIANT_PROOF_INSUFFICIENT",
                 holo_copy=h,candidate_copy=c,comparison=comparison)
            continue
        if terminal_proof:
            check=check|{"unobserved_terminal_envelope":terminal_proof}
        groups.append(dict(holo_copy=h,candidate_copy=c,**check))
    return groups if len(blockers) == starting_blockers else None



def crystal_environment(structure, method):
    if method == "ELECTRON MICROSCOPY":
        return "NOT_APPLICABLE_NONCRYSTALLOGRAPHIC"
    if method != "X-RAY DIFFRACTION":
        raise ValueError("complete-site method is not registered")
    cell = structure.cell
    if (not cell.is_crystal() or not np.isfinite(cell.volume) or cell.volume <= 0
            or not all(0 < angle < 180 for angle in (cell.alpha, cell.beta, cell.gamma))):
        return "XRAY_UNIT_CELL_MISSING_OR_INVALID"
    if not structure.spacegroup_hm or not structure.find_spacegroup():
        return "XRAY_SPACE_GROUP_MISSING_OR_INVALID"
    return None


def check_assignment(view, structure, copies, assembly, measured, independent=False, *,
                     method="X-RAY DIFFRACTION", local_alignment_policy=None, include_projection_evidence=False,
                     allow_exact_local_fit=False, neighbor_index=None, assembly_index=None,
                     check_deadline=None):
    hi, _, members, points, _, footprint, scope_reasons, target = view
    assignment = measured["assignment"]
    by_holo = Counter(x["holo_instance"] for x in measured.get("site_residues",()))
    blockers = sorted(set(scope_reasons)-{"HOLO_TARGET_OR_SITE_ALTERNATIVES"})
    if set(by_holo)!=set(dict(assignment)):
        blockers.append("NECESSARY_CHAIN_NOT_OBSERVED")
    if measured.get("site_residues_with_missing_or_different_atoms"):
        blockers.append("REQUIRED_SITE_ATOMS_UNOBSERVED_OR_DIFFERENT")
    if measured.get("zero_occupancy_nearby_review"):
        blockers.append("NEIGHBOR_ATOMS_WITH_ZERO_OCCUPANCY")
    global_fit = measured.get("global_ca_rmsd_A", float("inf"))
    local_fit = measured.get("local_pocket_ca_rmsd_A", float("inf"))
    global_fit_evidence = {}
    if global_fit > 3:
        register = measured.get("joint_chain_register", ())
        exact = (
            allow_exact_local_fit and method == "X-RAY DIFFRACTION" and target.get("complete")
            and np.isfinite(global_fit) and np.isfinite(local_fit) and local_fit <= 1
            and len(assignment) == len(register)
            and {(row["holo_copy"], row["candidate_copy"]) for row in register} == set(map(tuple, assignment))
            and all(row["construct_scope"] == "EXACT" for row in register)
            and sum(by_holo.values()) >= 4 and min(by_holo.values(), default=0) >= 3
            and {(r["holo_instance"], r["holo_label_seq"]) for r in measured["site_residues"]} == footprint
        )
        if exact:
            global_fit_evidence = {"exact_construct_local_fit": {
                "whole_receptor_rmsd_A": round(global_fit, 5), "local_rmsd_A": round(local_fit, 5),
                "observed_residues_per_required_copy": dict(by_holo),
            }}
        else:
            blockers.append("GLOBAL_RECEPTOR_FIT_ABOVE_LIMIT")
    if measured.get("local_pocket_ca_rmsd_A",float("inf"))>1.5:
        blockers.append("LOCAL_REQUIRED_SITE_FIT_ABOVE_LIMIT")
    if blockers:
        result = dict(status="COMPLETE_SITE_REQUIREMENTS_UNRESOLVED",blocking_evidence=blockers)
        fit_limits = {"GLOBAL_RECEPTOR_FIT_ABOVE_LIMIT", "LOCAL_REQUIRED_SITE_FIT_ABOVE_LIMIT"}
        if (target.get("complete") and set(blockers) <= fit_limits and by_holo
                and measured.get("joint_chain_register") and measured.get("mapped_site_observation")
                in {"NO_MEASURED_NEAR_NONWATER", "NEAR_NONWATER_NEEDS_REVIEW"}
                and {(r['holo_instance'], r['holo_label_seq']) for r in measured['site_residues']} == footprint
                and all(np.isfinite(measured.get(key, np.nan)) for key in ('global_ca_rmsd_A','local_pocket_ca_rmsd_A'))):
            result["correspondence_evidence"] = {
                "scope": "observed_corresponding_residues", "assignment": assignment,
                "site_residues": measured["site_residues"], "register": measured["joint_chain_register"],
                "local_pocket_ca_rmsd_A": measured.get("local_pocket_ca_rmsd_A"),
                "global_ca_rmsd_A": measured.get("global_ca_rmsd_A"),
                "target_space_occupancy": "UNRESOLVED", "standard_delivery_licensed": False,
            }
        return result
    if not target["complete"]:
        return dict(status="COMPLETE_TARGET_SCOPE_UNRESOLVED",
                    blocking_evidence=[issue["reason"] for issue in target["issues"]])
    with_alternatives = ("HOLO_TARGET_OR_SITE_ALTERNATIVES" in scope_reasons or
                         measured.get("candidate_site_alternatives"))
    if with_alternatives:
        conformers,reason = compatible_receptor_anchors(hi,copies,measured)
        if conformers is None:
            return dict(status=reason)
    else:
        anchors=footprint_anchors(hi,copies,measured)
        if anchors is None:
            return dict(status="COMPLETE_SITE_PROJECTION_UNRESOLVED")
        conformers=[anchors]
    fits=[]
    local_alignment_trials = []
    repair_used = False
    for conformer_index, (h,c) in enumerate(conformers):
        if len(h)<3 or min(np.linalg.matrix_rank(x-x.mean(axis=0)) for x in (h,c))<2:
            return dict(status="COMPLETE_SITE_PROJECTION_UNRESOLVED")
        rot, trans, err=align_coordinates(h,c)
        errors=np.linalg.norm(h@rot+trans-c,axis=1)
        if err>1.5 or any(x>2.0 for x in errors):
            rejected = dict(status="REQUIRED_SIDE_LOCAL_FIT_UNRESOLVED", largest_anchor_error_A=float(max(errors)))
            if local_alignment_policy is None:
                return rejected
            support = mapped_local_shell(hi,copies,measured) if local_alignment_policy == TRIAL else ()
            alternative, evidence = trial_ensemble(
                h, c, points, measured["site_residues"], independent=independent, supporting_rows=support
            )
            local_alignment_trials.append(evidence | {"receptor_conformer_index": conformer_index})
            if local_alignment_policy != TRIAL or not alternative:
                return rejected | {"local_alignment_trials": local_alignment_trials}
            repair_used = True
            fits.extend(alternative)
            continue
        full,trials=placements(points,h,c,independent)
        if not trials:
            return dict(status="COMPLETE_TARGET_PLACEMENT_NOT_STABLE", alternate_fits=0)
        fits.extend([full,*trials])
    # Use the full direct-site fit for the canonical compatible receptor
    # conformer. The alternatives list may be permuted without moving this reference.
    canonical = min(conformers, key=lambda pair: tuple(
        (tuple(h), tuple(c)) for h, c in zip(*pair, strict=True)
    ))
    reference, _, _ = fit(*canonical, points, independent=independent)
    maximum_shift = max(max_shift(reference, projected) for projected in fits)
    diagnostic = {"local_alignment_trials": local_alignment_trials} if local_alignment_trials else {}
    if not np.isfinite(maximum_shift) or maximum_shift > 1.5:
        return dict(status="COMPLETE_TARGET_PLACEMENT_NOT_STABLE", projections=len(fits),
                    max_target_shift_from_reference_A=maximum_shift, **diagnostic)
    elements=[atom["element"] for member in members for atom in member["observed_heavy_atoms"]]
    selected=sorted(dict(assignment).values())
    anchor=copies[selected[0]][0]
    environment=crystal_environment(structure,method)
    alternatives=target.get("target_conformers")
    states=alternatives or [{"indices":list(range(len(points))),"member_altlocs":[]}]
    if len(fits)*len(states)>128:
        return dict(status="JOINT_RECEPTOR_TARGET_CONFORMER_BUDGET",
                    blocking_evidence=["too many receptor placements times target states"])
    inspected=[]
    state_decisions = []
    zero_occupancy_by_state = []
    for state in states:
        if check_deadline is not None:
            check_deadline()
        indices=state["indices"]
        geometry=[fit[indices] for fit in fits]
        symbols=[elements[i] for i in indices]
        assembled = partner_clearance(
            structure, copies, structure[0].num, assignment, geometry, symbols,
            retain_components=include_projection_evidence,
            residue_index=assembly_index() if assembly_index is not None else None,
        )
        if environment is None:
            alt=chr(0)
            selected_copies = [(copies[key][1], copies[key][0].transform) for key in selected]
            lookup = (cached_candidate_neighbors(structure, structure[0].num, anchor,
                                                 selected_copies, neighbor_index, check_deadline)
                      if neighbor_index is not None else None)
            observations = [
                candidate_neighborhood(
                    structure, {"model":structure[0].num}, anchor, [(alt, placed, symbols)],
                    measured["local_pocket_ca_rmsd_A"],
                    additional_fits=[{alt: xyz} for i, xyz in enumerate(geometry) if i != j],
                    selected_copies=selected_copies, lookup=lookup,
                )
                for j, placed in enumerate(geometry)
            ]
            projection_statuses = [observation["status"] for observation in observations]
            consensus = (projection_statuses[0] if len(set(projection_statuses)) == 1 else HOLD)
            representative = min(range(len(geometry)), key=lambda i: max_shift(reference[indices], geometry[i]))
            crystal = observations[representative] | {"status":consensus, "projection_statuses":projection_statuses}
        else:
            crystal={"status":environment,"groups":[]}
        steric=assembled["status"]
        if crystal["status"]==OUT:
            state_status=OUT
        elif steric!=EMPTY or crystal["status"] not in (EMPTY,"NOT_APPLICABLE_NONCRYSTALLOGRAPHIC"):
            state_status=HOLD
        else:
            state_status=EMPTY
        inspected.append(dict(atoms=len(indices),member_altlocs=state["member_altlocs"],status=state_status,
                              assembly=assembled,crystal=crystal))
        state_decisions.append(dict(atom_indices=indices, member_altlocs=state["member_altlocs"],
                                    status=state_status, assembly_status=steric, crystal_status=crystal["status"],
                                    crystal_projection_statuses=crystal.get("projection_statuses", [])))
        if assembled.get("component_clearance") and state_status == HOLD:
            state_decisions[-1]["unresolved_component_clearance"] = assembled["component_clearance"]
        if assembled["zero_occupancy_contacts"]:
            zero_occupancy_by_state.append({"target_altlocs": state["member_altlocs"],
                                            "contacts": assembled["zero_occupancy_contacts"]})
    first=inspected[0]
    statuses={row["status"] for row in inspected}
    disposition=next(iter(statuses)) if len(statuses)==1 else "TARGET_CONFORMER_COMPETITION_OR_CLEARANCE_DIFFERS"
    return dict(status=disposition,assembly=first["assembly"],crystal=first["crystal"],site_rows=measured["site_residues"],
                assignment=assignment,projections=len(fits),scope=SCOPE,
                per_holo_chain_residue_counts=dict(by_holo), target_state_decisions=state_decisions,
                **({"assembly_zero_occupancy_contacts": zero_occupancy_by_state} if zero_occupancy_by_state else {}),
                max_target_shift_from_reference_A=maximum_shift,
                **({"target_placement_xyz_A": [placement.tolist() for placement in fits],
                    "target_reference_xyz_A": reference.tolist()} if repair_used or include_projection_evidence else {}),
                **({"target_state_clearance":inspected} if alternatives else {}),
                **({"receptor_conformer_count":len(conformers)} if with_alternatives else {}),
                **diagnostic, **global_fit_evidence)


def conformer_component_clearance(block, copies, contacts, placements):
    """Measure every originally unresolved component against every accepted placement."""
    if not contacts:
        return []
    if not placements:
        return None
    targets = [cKDTree(points) for points in placements]
    evidence = []
    for contact in contacts:
        instance, author, number, component = component_key(contact)
        if instance not in copies:
            return None
        operator, _, rows = copies[instance]
        found = [residue for chain, residue in rows
                 if (chain, str(residue.seqid), residue.name) == (author, str(number), component)]
        if len(found) != 1 or found[0].entity_type != gemmi.EntityType.NonPolymer:
            return None
        atoms = positive_heavy(found[0], operator)
        expected = set(ccd_heavy_atoms(block, component) or ())
        if not expected or {atom["name"] for atom in atoms} != expected or not complete_altlocs(atoms, expected):
            return None
        metal = any(gemmi.Element(atom["element"]).is_metal for atom in atoms)
        if metal != bool(contact.get("contains_observed_metal")):
            return None
        coordinates = [a["xyz"] for a in atoms]
        closest = [float(min(t.query(coordinates)[0])) for t in targets]
        # A clear target surface does not establish native metal coordination.
        # Require the entire uncertain metal-bearing component to be outside the local shell.
        limit = 6. if metal else 4.
        if not all(np.isfinite(d) and d > limit for d in closest):
            return None
        evidence.append({"component": component_key(contact), "metal_bearing": metal,
                         "minimum_distance_to_target_A": round(min(closest), 5), "placements": len(closest)})
    return evidence


def single_receptor_conformer_clearance(case, hb, hs, cb, cs, observation):
    """Recheck one exact candidate copy with the whole-site conformer engine."""
    if len(hs) != 1 or len(cs) != 1 or cs[0].num != observation["model"]:
        return {"status": "CONFORMER_MODEL_SCOPE_UNRESOLVED"}
    identity = case["identity"]
    if len(identity["binding_instances"]) != 1:
        return {"status": "CONFORMER_RECEPTOR_SCOPE_UNRESOLVED"}
    view = holo_view(hb, hs, hs[0], identity, allow_aligned_register=True)
    assembly = str(observation["assembly"])
    mapping = {identity["binding_instances"][0][0]: observation["instance"]}
    observations = inspect_observation(view, hs, cb, cs, cs[0], assembly, 32, allow_aligned_register=True)
    match = [row for row in observations.get("assignments", ())
             if dict(row["assignment"]) == mapping and not row.get("measurement_gap")]
    if len(match) != 1 or not match[0]["candidate_site_alternatives"] or not all(
            row["construct_scope"] == "EXACT" for row in match[0]["joint_chain_register"]):
        return {"status": "CONFORMER_EXACT_COPY_UNRESOLVED"}
    measured = match[0]
    ordinary_site = {(row["holo_label_seq"], row["candidate_label_seq"]) for row in observation["mapped_site"]}
    whole_site = {(row["holo_label_seq"], row["candidate_label_seq"]) for row in measured["site_residues"]}
    if ordinary_site != whole_site:
        return {"status": "CONFORMER_FOOTPRINT_DIFFERS"}
    copies = assembly_instances(cs, assembly, cs[0], include_water=True)
    # One immutable index for this exact model. Screening and independent
    # readback each retain their own fits, query cache and occupancy decisions.
    @lru_cache(maxsize=1)
    def neighbor_index():
        return build_neighbor_index(cs, cs[0].num, 3.6)

    screening = check_assignment(view, cs, copies, assembly, measured, include_projection_evidence=True,
                                 neighbor_index=neighbor_index)
    if screening["status"] != EMPTY:
        return screening
    readback = check_assignment(view, cs, copies, assembly, measured, independent=True,
                                include_projection_evidence=True, neighbor_index=neighbor_index)
    if difference := complete_readback_difference(screening, readback):
        return {"status": "CONFORMER_READBACK_DIFFERS", "difference": difference}
    contacts = observation["decision"].get("unresolved_nonwater_contacts", ())
    first = conformer_component_clearance(cb, copies, contacts, screening.get("target_placement_xyz_A", ()))
    second = conformer_component_clearance(cb, copies, contacts, readback.get("target_placement_xyz_A", ()))
    if first is None or second is None or not same_readback_evidence(first, second):
        return {"status": "CONFORMER_COMPONENT_CLEARANCE_UNRESOLVED"}
    return readback | {"component_clearance": second}


def check_construct_compatibility(result, measured, hb, cb, hs, cs, hi, ci, holo_assembly, assembly):
    if result["status"] != EMPTY or all(c["construct_scope"] == "EXACT" for c in measured["joint_chain_register"]):
        return result
    observation = measured | {"holo_assembly": holo_assembly, "candidate_assembly": assembly}
    blockers = []
    support = construct_evidence(hb, cb, hs, cs, hi, ci, observation, blockers)
    if support is None:
        return result | {"status": "COMPLETE_SITE_CONSTRUCT_COMPATIBILITY_UNRESOLVED", "blocking_evidence": blockers}
    return result | {"construct_evidence": support}


def local_construct_footprint(result, tested, measured, hb, cb, hs, cs, view, copies, assembly,
                              *, retain_deposited_terminal=False):
    if (result["status"] != EMPTY or tested["status"] != "COMPLETE_SITE_CONSTRUCT_COMPATIBILITY_UNRESOLVED"
            or any(row["reason"] != "CONSTRUCT_UNOBSERVED_DIFFERENCE_SCOPE_UNRESOLVED"
                   for row in tested["blocking_evidence"])):
        return None
    # The projection already survived target, fit, assembly, and crystal checks.
    # Use all admitted placements and all same-side support examined by the trial.
    support = mapped_local_shell(view[0],copies,measured) if result.get("local_alignment_trials") else ()
    local_target = {
        "holo": [*view[3], *(row["holo_xyz"] for row in support)],
        "candidate": [*(xyz for fit in result["target_placement_xyz_A"] for xyz in fit),
                      *(row["candidate_xyz"] for row in support)],
    }
    context = measured | {"candidate_assembly": assembly}
    evidence = construct_evidence(hb,cb,hs,cs,view[0],copies,context,local_target=local_target)
    if evidence is None or not any("limited_interface_context" in finding for chain in evidence
                                   for finding in chain.get("unobserved_terminal_envelope",())):
        terminal = tested["blocking_evidence"]
        if (not retain_deposited_terminal or not terminal
                or not all(x.get("deposited_terminal_identity") for x in terminal)):
            return None
        # Unobserved termini may still affect the pocket or its assembly. Keep
        # the measured footprint and the blocker with no full-use credential.
        evidence = [{"deposited_unobserved_terminal": terminal,
                     "complete_construct_compatibility": "UNRESOLVED"}]
    return {k:result[k] for k in ("site_rows","projections","target_state_decisions",
        "target_reference_xyz_A","target_placement_xyz_A","max_target_shift_from_reference_A")} | {
        "status":"LOCAL_OBSERVED_FOOTPRINT_NO_COMPETING_OCCUPANCY",
        "standard_blockers":tested["blocking_evidence"],"construct_evidence":evidence,
        "alignment_support":[{key:row[key] for key in ("holo_instance","candidate_instance",
                                            "holo_label_seq","candidate_label_seq")} for row in support],
        "scope":LOCAL_CONSTRUCT_SCOPE}


def measure(root, sid, pdb, pin, metadata, assignment_budget, assembly_budget, *,
            independent=False, selected_assemblies=None, check_deadline=None):
    if check_deadline is not None:
        check_deadline()
    if outside_xray_scope(metadata) and metadata.get("complete_method_scope")!="REVIEWED_ELECTRON_MICROSCOPY":
        return dict(status="SCOPE",reason="EXPERIMENT_METHOD_OUTSIDE_TESTED_SCOPE",system_id=sid,pdb=pdb)
    if not pin.get("source"):
        reason = ("ARCHIVE_SLOT_QUEUE_EXHAUSTED" if pin.get("origin") == "archive_slot_queue_exhausted"
                  else "PINNED_ORIGINAL_UNAVAILABLE")
        return dict(status="TECHNICAL",reason=reason,system_id=sid,pdb=pdb)
    run_config = read_json(root/"run.json")
    aligned_register = aligned_register_enabled(root)
    case, hb, hs, view = holo_case(root,sid,allow_aligned_register=aligned_register)
    local_alignment_policy = run_config.get("complete_local_alignment")
    if local_alignment_policy not in (None, AUDIT, TRIAL):
        raise ValueError("unknown frozen complete local alignment policy")
    role=read_holo_role(run_config["catalog"],case)
    signed=read_json(root/"holo_role_review.json").get(sid)
    scope_file=root/"reviewed_holo_complete_scope.json"
    scope=read_json(scope_file).get(sid) if scope_file.is_file() else None
    ident=case["identity"]
    supplied_role = bool(signed and signed.get("system_id")==sid and signed["identity"]==ident
                         and signed["assertion"]=="OBSERVED_BOUND_TARGET")
    signed_complete = bool(scope and scope["system_id"]==sid and scope["identity"]==ident
        and scope["assertion"]=="OBSERVED_COMPLETE_TARGET_SCOPE" and scope["basis"]
        and scope["source_mmcif_sha256"]==ident["source_sha256"]
        and scope["first_model"]==ident["model_scope"][0] and str(scope["assembly"])==ident["assembly"]
        and scope["target_heavy_atom_count"]==len(view[3])
        and {r["copy"] for r in scope["required_receptor_copies"]}=={r[0] for r in ident["binding_instances"]}
        and {(r["copy"],r["label_asym"],r["author_chain"],str(r["author_seq"]),r["ccd"])
             for r in scope["target_members"]}=={(r[0],r[1],r[4],str(r[5]),r[6]) for r in ident["target_residue_instances"]}
        and not scope["scope_readback_issues"] and view[7]["complete"])
    scope_role = "SEALED_HOLO_ROLE" if role["role"]=="PASS" else "REVIEWED_EXACT_TARGET_INSTANCE" if supplied_role else (
        "INDEPENDENT_COMPLETE_TARGET_WITH_OBSERVED_CONTACTS" if role["role"]=="REVIEW" and signed_complete else "UNRESOLVED")
    if role['role'] not in ('PASS','REVIEW'):
        view=(*view[:6],view[6]+['HOLO_ROLE_OUTSIDE_SCOPE'],view[7])
    path,digest,_,version=pin["source"]
    if version!=pin.get("revision") or (pin.get("expected_sha256") and pin["expected_sha256"]!=digest):
        raise ValueError("resolved original differs from frozen source identity")
    cb, cs, _ = open_original(path,pdb,version,digest)
    methods=[gemmi.cif.as_string(m) for m in cb.find_values("_exptl.method")]
    permitted = (["ELECTRON MICROSCOPY"] if metadata.get("complete_method_scope")=="REVIEWED_ELECTRON_MICROSCOPY"
                 else ["X-RAY DIFFRACTION"])
    if methods != permitted or len(cs)!=1:
        return dict(status="SCOPE",reason="FIXED_SOURCE_METHOD_OR_MODEL_OUTSIDE_SCOPE",system_id=sid,pdb=pdb)
    assemblies = sorted({x.name for x in cs.assemblies})
    if not assemblies or len(assemblies)>assembly_budget:
        return dict(status="REVIEW",reason="ASSEMBLY_ENUMERATION_BUDGET",system_id=sid,pdb=pdb)
    method = methods[0]
    crystal_gap = crystal_environment(cs, method)
    if crystal_gap and method == "X-RAY DIFFRACTION":
        return dict(status="REVIEW",reason=crystal_gap,system_id=sid,pdb=pdb)
    if selected_assemblies is not None:
        assemblies = [x for x in assemblies if x in selected_assemblies]
    observed_evidence_mode = run_config.get("complete_observed_target_evidence", False)
    if type(observed_evidence_mode) is not bool:
        raise ValueError("complete_observed_target_evidence must be a Boolean")
    terminal_oxygen_mode = run_config.get("complete_observed_terminal_oxygen", False)
    if type(terminal_oxygen_mode) is not bool or (terminal_oxygen_mode and not observed_evidence_mode):
        raise ValueError("terminal oxygen observations require the observed-target evidence route")
    observed = (observed_target_view(hb, ident, view, terminal_oxygen=terminal_oxygen_mode)
                if observed_evidence_mode and method == "X-RAY DIFFRACTION" else None)
    partial_results, local_construct_results = [], []
    local_construct = run_config.get("complete_construct_footprint", False)
    terminal_footprint = run_config.get("complete_retain_deposited_terminal_footprint", False)
    if type(terminal_footprint) is not bool or (terminal_footprint and not local_construct):
        raise ValueError("deposited terminal observations require the construct footprint route")
    allow_exact_local_fit = run_config.get("complete_allow_exact_local_fit", False)
    if type(allow_exact_local_fit) is not bool:
        raise ValueError("complete_allow_exact_local_fit must be a Boolean")
    if type(local_construct) is not bool:
        raise ValueError("complete_construct_footprint must be a Boolean")
    @lru_cache(maxsize=1)
    def neighbor_index():
        return build_neighbor_index(cs, cs[0].num, 3.6)

    reports, candidates = [], []
    for assembly in assemblies:
        if check_deadline is not None:
            check_deadline()
        copies = assembly_instances(cs, assembly, cs[0], include_water=True)
        observations = inspect_observation(
            view, hs, cb, cs, cs[0], assembly, assignment_budget, copies=copies,
            allow_aligned_register=aligned_register,
            measure_bounded_prefix=run_config.get("complete_measure_bounded_prefix", False),
            check_deadline=check_deadline,
        )

        @lru_cache(maxsize=1)
        def assembly_index():
            return assembly_residue_index(copies, check_deadline)

        scanned=[]
        for measured in observations.get("assignments",()):
            if check_deadline is not None:
                check_deadline()
            alignment_options = {"local_alignment_policy": local_alignment_policy} if local_alignment_policy else {}
            scope_options = {"include_projection_evidence": True} if local_construct and method == "X-RAY DIFFRACTION" else {}
            placed=check_assignment(view,cs,copies,assembly,measured,independent,method=method,
                                    allow_exact_local_fit=allow_exact_local_fit, neighbor_index=neighbor_index,
                                    assembly_index=assembly_index, check_deadline=check_deadline,
                                    **scope_options, **alignment_options)
            tested=check_construct_compatibility(placed,measured,hb,cb,hs,cs,view[0],copies,ident["assembly"],assembly)
            if scope_options and (limited := local_construct_footprint(placed,tested,
                    measured | {"holo_assembly":ident["assembly"]},hb,cb,hs,cs,view,copies,assembly,
                    retain_deposited_terminal=terminal_footprint)):
                local_construct_results.append({"assembly":assembly,"model":cs[0].num,
                                               "assignment":measured["assignment"],"measurement":limited})
            if observed is not None:
                limited, _ = observed
                checked = check_assignment(limited,cs,copies,assembly,measured,independent,method=method,
                                           include_projection_evidence=True, neighbor_index=neighbor_index,
                                           assembly_index=assembly_index, check_deadline=check_deadline,
                                           **alignment_options)
                checked = check_construct_compatibility(checked,measured,hb,cb,hs,cs,view[0],copies,ident["assembly"],assembly)
                partial_results.append({
                    "assembly": assembly, "model": cs[0].num, "assignment": measured["assignment"],
                    "measurement": {k: checked[k] for k in (
                        "status", "blocking_evidence", "site_rows", "projections", "target_state_decisions",
                        "assembly_zero_occupancy_contacts", "max_target_shift_from_reference_A", "target_reference_xyz_A",
                        "target_placement_xyz_A", "local_alignment_trials", "construct_evidence",
                    ) if k in checked},
                })
            if method == "ELECTRON MICROSCOPY" and tested["status"] == EMPTY:
                tested = {**tested, "coordinate_status": EMPTY, "status": "EM_TARGET_SPACE_EVIDENCE_REQUIRED"}
            scanned.append({"assignment":measured["assignment"],"status":tested["status"],
                            **({"coordinate_status": tested["coordinate_status"]} if "coordinate_status" in tested else {}),
                            **({"correspondence_evidence":tested["correspondence_evidence"]} if "correspondence_evidence" in tested else {}),
                            **({"blocking_evidence":tested["blocking_evidence"]} if tested.get("blocking_evidence") else {}),
                            **({"chain_register":[{k:row[k] for k in ("holo_copy","candidate_copy","identity_evidence")}
                                for row in measured.get("joint_chain_register",())]} if aligned_register else {}),
                            **{k: tested[k] for k in ("local_alignment_trials", "target_state_decisions",
                                                       "assembly_zero_occupancy_contacts",
                                                       "max_target_shift_from_reference_A") if k in tested}})
            if tested["status"]!=EMPTY:
                continue
            claims=[{k:chain[k] for k in ("holo_copy","candidate_copy","identity_evidence","holo_entity",
                         "candidate_entity","holo_taxon","candidate_taxon","register_sha256","source_taxa") if k in chain}
                    for chain in measured["joint_chain_register"]
                    if chain["identity_evidence"] in (
                        "EXACT_DEPOSITED_MONOMERS_AND_TAXON", ALIGNED_REGISTER, MULTI_ACCESSION_EXACT, COMPOSITE_SOURCE_EXACT)]
            if claims:
                tested["fallback_chain_identity_proof"]=claims
            register=[list(row) for row in measured["assignment"]]
            anchor=register[0][1]
            _,label,rows=copies[anchor]
            candidates.append(dict(assembly=assembly,model=cs[0].num,instance=anchor,
                author_chain=next(a for a,r in rows if r.entity_type==gemmi.EntityType.Polymer),
                label_asym=label,required_chain_assignment=register,measurement=tested))
        reports.append({"assembly":assembly,"mapping_status":observations["status"],
                        **{key:observations[key] for key in ("copy_options","identity_gaps","assignment_gate","assignment_limit",
                                                             "unpaired_required_copies") if key in observations},
                        "assignment_groups":observations.get("equivalent_assignment_classes",[]),
                        "candidate_measurements":scanned})
    # Do not merge assignments sharing one anchor, or place one copy into multiple necessary sides.
    return dict(status="PASS" if candidates else "REVIEW",system_id=sid,pdb=pdb,
                 target_members=view[2],target_scope=view[7],holo_scope_reasons=view[6],holo_role_basis=scope_role,
                 holo_ligand_role=role['role'],
                 candidate_source={"path":path,"sha256":digest,"revision":version},
                 candidate_copies=candidates,assemblies=reports,policy=SCOPE,
                 **({"observed_target_evidence": {"scope": observed[1], "observations": partial_results}}
                    if observed is not None else {}),
                 **({"construct_footprint_evidence": {
                        "scope":{"definition":LOCAL_CONSTRUCT_SCOPE, "target_members":view[2],
                                 "required_receptor_footprint":sorted(view[5]),
                                 "unresolved":"unobserved termini or comparability of the contacted assembly interface"},
                        "observations":local_construct_results}}
                    if local_construct_results else {}))


def source_signature(pin):
    if not (source := pin.get("source")):
        return {"source":None,"error":pin.get("source_error"),"origin":pin.get("origin")}
    path = Path(source[0])
    try:
        stat = path.stat()
        state = [stat.st_dev,stat.st_ino,stat.st_size,stat.st_ctime_ns,stat.st_mtime_ns]
    except OSError as error:
        state = [type(error).__name__,error.errno]
    return {"source":list(source),"file_state":state}


def complete_configuration_digest(root):
    """Online additions never change the registered inputs of an existing relation."""
    online=root/"online_policy.json"
    if online.is_file():
        frozen=read_json(root/"complete_inputs.json")
        if frozen.get("online_mode")=="incremental_query":
            registration=sha(online)
            if frozen["online_policy_sha256"]!=registration:
                raise ValueError("the frozen snapshot belongs to a different online registration")
            return registration
    return sha(root/"complete_inputs.json")



def publish_attempt(snapshot, current, row):
    """Keep the immutable attempt and atomically point the current name at its bytes."""
    if snapshot.is_symlink() or not snapshot.is_file():
        raise ValueError("complete snapshot must be a regular file")
    with tempfile.TemporaryDirectory(dir=current.parent, prefix=".publish-") as directory:
        temp = Path(directory) / "screen.json"
        try:
            os.link(snapshot, temp)
        except OSError as exc:
            if exc.errno not in (errno.EXDEV, errno.EPERM, errno.EOPNOTSUPP, errno.ENOSYS, errno.EMLINK):
                raise
            durable_json(current, row)
            return
        os.replace(temp, current)
        if os.name == "posix":
            sync_path(current.parent)


def measure_one(args, *, check_deadline=None):
    root,sid,pdb,pin,metadata,assignment_budget,assembly_budget=args
    folder=site_path(root,sid)/"screen"/pdb
    result=folder/"screen.json"
    folder.mkdir(parents=True,exist_ok=True)
    with writer_lock(folder/".complete-screen.lock"):
        binding=digest({"sid":sid,"pdb":pdb,"metadata":metadata,"revision":pin.get("revision"),
                        "manifest":complete_configuration_digest(root),
                        "assignments":assignment_budget,"assemblies":assembly_budget})
        evidence=source_signature(pin)
        snapshots=folder/"attempts"
        snapshots.mkdir(exist_ok=True)
        history=sorted(snapshots.glob("*.json"))
        if history:
            last=read_json(history[-1])
            if last["complete_binding"]!=binding:
                raise ValueError("complete-site recovery history has different frozen inputs")
            if not result.is_file() or last["complete_attempt"]>read_json(result)["complete_attempt"]:
                publish_attempt(history[-1], result, last)
        if result.is_file():
            saved=read_json(result)
            if saved["complete_binding"]!=binding:
                raise ValueError("complete-site screen does not match the frozen Run")
            if saved["status"]=="SCOPE" or saved["source_signature"]==evidence:
                return saved["status"]
            before=saved["source_signature"].get("source")
            after=evidence.get("source")
            if before and after and before[1]!=after[1]:
                raise ValueError("complete-site source content pin changed within a Run")
            if saved["status"]!="TECHNICAL":
                # Preserve committed geometry and its receipt. The publisher
                # checks the actual asset bytes before serving this result.
                return saved["status"]
        previous=len(history)
        if previous>=4:
            return "TECHNICAL"
        try:
            budget = {"check_deadline": check_deadline} if check_deadline is not None else {}
            row=measure(root,sid,pdb,pin,metadata,assignment_budget,assembly_budget,**budget)
            if check_deadline is not None:
                check_deadline()
        except (OSError,ValueError,RuntimeError,np.linalg.LinAlgError) as error:
            row=dict(status="TECHNICAL",reason=str(error),system_id=sid,pdb=pdb)
        # A change while reading is retryable even when the returned measurement succeeded.
        if source_signature(pin)!=evidence:
            row=dict(status="TECHNICAL",reason="SOURCE_CHANGED_DURING_MEASUREMENT",system_id=sid,pdb=pdb)
        row.update(complete_binding=binding,source_signature=evidence,complete_attempt=previous+1)
        snapshot = snapshots / f"{previous+1:03d}.json"
        durable_json(snapshot, row, compact=True)
        publish_attempt(snapshot, result, row)
    return row["status"]


def complete_screen_job(job):
    root,sid,pdb,_,pin,metadata,_ = job
    cfg=read_json(root/"complete_inputs.json")
    status = measure_one((root,sid,pdb,pin,metadata,cfg["max_assignments"],cfg["max_assemblies"]),
                         check_deadline=online_candidate_deadline(root))
    return sid,pdb,status


def online_complete_receipt(root,sid,pdb):
    cfg=read_json(root/"complete_inputs.json")
    row=read_json(site_path(root,sid)/"screen"/pdb/"screen.json")
    original=row["candidate_source"]
    check_reference_file(original["path"],original["sha256"])
    pins={pdb:{"revision":original["revision"],"source":[original["path"],original["sha256"],
              Path(original["path"]).stat().st_size,original["revision"]]}}
    return complete_receipt(root,sid,pdb,pins,read_json(root/"metadata.json"),cfg,
                            check_deadline=online_candidate_deadline(root, delivery=True))


def holo_reference(root,sid,source_sha,catalog):
    case,_,_,_=holo_case(root,sid)
    assert case["identity"]["source_sha256"]==source_sha
    return resolve_holo_reference(catalog,case,{"source":case["source_uri"]})


def same_readback_evidence(screened, reread):
    """Match discrete evidence exactly, tolerating only float roundoff in Å."""
    if isinstance(screened, dict) and isinstance(reread, dict):
        return screened.keys() == reread.keys() and all(
            same_readback_evidence(value, reread[key]) for key, value in screened.items()
        )
    if isinstance(screened, (tuple, list)) and isinstance(reread, (tuple, list)):
        return len(screened) == len(reread) and all(
            same_readback_evidence(a, b) for a, b in zip(screened, reread)
        )
    if type(screened) is not type(reread):
        return False
    if isinstance(screened, float):
        return np.isfinite(screened) and np.isfinite(reread) and isclose(
            screened, reread, rel_tol=0, abs_tol=READBACK_TOLERANCE_A
        )
    return screened == reread


def complete_readback_difference(screened, reread):
    if reread is None:
        return "ASSIGNMENT_NOT_CONFIRMED"
    if screened.get("status") != EMPTY or reread.get("status") != EMPTY:
        return "COMPLETE_SITE_DECISION_DIFFERS"
    for field in ("assignment", "site_rows", "per_holo_chain_residue_counts", "projections",
                  "receptor_conformer_count", "target_state_decisions", "local_alignment_trials",
                  "target_placement_xyz_A", "target_reference_xyz_A", "max_target_shift_from_reference_A",
                  "construct_evidence", "fallback_chain_identity_proof", "exact_construct_local_fit"):
        if not same_readback_evidence(screened.get(field), reread.get(field)):
            return field
    # A repaired pass requires the explicit mechanism and all projection coordinates on both sides.
    if trials := screened.get("local_alignment_trials"):
        fields = {"omitted_direct_anchor", "per_required_side", "mapped_local_support", "trials", "receptor_conformer_index"}
        if (not screened.get("target_placement_xyz_A") or not screened.get("target_reference_xyz_A")
                or not screened.get("target_state_decisions")
                or any(not fields <= trial.keys() for trial in trials)):
            return "REPAIR_EVIDENCE_INCOMPLETE"
    return None


def local_assembly_export(folder, pdb, assembly, structure):
    asset = folder / f"complete_{pdb}_{assembly}.cif"
    qc_path = asset.with_suffix(".readback.json")
    if asset.is_file() and qc_path.is_file():
        qc = read_json(qc_path)
        check_reference_file(asset, qc["sha256"])
    else:
        staged = asset.with_suffix(".partial.cif")
        staged.unlink(missing_ok=True)
        qc = write_assembly(structure, assembly, staged)
        if asset.exists():
            check_reference_file(asset, qc["sha256"])
            staged.unlink()
        else:
            staged.replace(asset)
        durable_json(qc_path, qc)
    return {"path": str(asset), "qc": qc}


def complete_receipt(root,sid,pdb,pins,metadata,cfg,*,check_deadline=None):
    site=site_path(root,sid)
    p=site/"screen"/pdb/"screen.json"
    measured=read_json(p)
    folder=site/"deliveries"
    old=folder/(pdb+".verified.json")
    if old.is_file():
        receipt=read_json(old)
        if receipt["screen_sha256"]!=sha(p) or receipt["complete_site_configuration_sha256"]!=complete_configuration_digest(root):
            raise ValueError("complete site readback has different frozen inputs")
        for source,digest in receipt["file_sha256"].items():
            check_reference_file(source,digest)
        return receipt
    if check_deadline is not None:
        check_deadline()
    case,_,_,_=holo_case(root,sid)
    ref,ref_audit=holo_reference(root,sid,case["identity"]["source_sha256"],cfg["catalog"])
    requested={o["assembly"] for o in measured["candidate_copies"]}
    holo_case.cache_clear()
    reread=measure(root,sid,pdb,pins[pdb],metadata[pdb],cfg["max_assignments"],cfg["max_assemblies"],
                   independent=True,selected_assemblies=requested,
                   **({"check_deadline": check_deadline} if check_deadline is not None else {}))
    def key(o):
        return (o["assembly"],o["model"],tuple(map(tuple,o["required_chain_assignment"])))
    confirmed={key(o):o for o in reread.get("candidate_copies",())}
    assets={ref_audit["path"]:ref_audit}
    records,audits=[],[]
    source=measured["candidate_source"]
    _,structure,_=open_original(source["path"],pdb,source["revision"],source["sha256"])
    folder.mkdir(parents=True,exist_ok=True)
    done={}
    mismatches=[]
    if any(not same_readback_evidence(measured.get(field), reread.get(field))
           for field in ("target_members", "target_scope")):
        raise DeliveryGeometryRejected("complete target identity or scope differs on original readback")
    for item in measured["candidate_copies"]:
        if check_deadline is not None:
            check_deadline()
        final=confirmed.get(key(item))
        difference=complete_readback_difference(item["measurement"], final["measurement"] if final else None)
        if difference is not None:
            mismatches.append({"assembly": item["assembly"], "model": item["model"],
                               "assignment": item["required_chain_assignment"], "difference": difference})
            continue
        if item["assembly"] not in done:
            export_config = read_json(root / "run.json")
            if export_cache := export_config.get("complete_assembly_cache"):
                done[item["assembly"]] = shared_assembly(
                    export_cache, source, pdb, item["assembly"], item["model"], structure, write_assembly,
                    compress=export_config.get("gzip_assemblies", False),
                )
            else:
                done[item["assembly"]] = local_assembly_export(folder, pdb, item["assembly"], structure)
            asset = done[item["assembly"]]
            assets[asset["path"]] = asset["qc"]
        obs={k:v for k,v in item.items() if k!="measurement"}
        records.append(dict(ref,system_id=sid,candidate=pdb,apo_original=source,
            apo_observation=obs,apo_assembly=done[item["assembly"]],mapped_site=final["measurement"]["site_rows"],
            scope=SCOPE,holo_target_members=measured["target_members"],complete_target_scope=measured["target_scope"],
            role_evidence={"basis":measured["holo_role_basis"]}, holo_ligand_role=measured['holo_ligand_role'],
            **({"construct_comparison":final["measurement"]["construct_evidence"]} if
                "construct_evidence" in final["measurement"] else {}),
            **({"fallback_chain_identity_proof":final["measurement"]["fallback_chain_identity_proof"]}
               if "fallback_chain_identity_proof" in final["measurement"] else {})))
        audits.append(dict(system_id=sid,pdb=pdb,neighborhood_version=NEIGHBORHOOD_VERSION,
            candidate_neighborhood={"status":EMPTY,"whole_site":final["measurement"]},
            holo_neighborhood={"status":"ALL_REQUIRED_RECEPTORS_SCOPE_OBSERVED"},
            target_projection="MEASURED_NO_OVERLAP",
            complete_site_readback=dict(required_chain_count=len(obs["required_chain_assignment"]),
                target_member_count=len(measured["target_members"]),same_map=True,full_target=True,
                evidence_version=COMPLETE_READBACK_EVIDENCE_VERSION, numeric_tolerance_A=READBACK_TOLERANCE_A)))
    if not records:
        details = ", ".join(sorted({m["difference"] for m in mismatches}))
        raise DeliveryGeometryRejected(f"no complete assignment survived physical source readback: {details}")
    file_sha256={source["path"]:source["sha256"],case["source_uri"]:case["identity"]["source_sha256"],
                 ref["holo_system"]["path"]:ref["holo_system"]["sha256"],
                 ref["holo_source_mapping"]["path"]:ref["holo_source_mapping"]["sha256"]}
    for asset in done.values():
        file_sha256[asset["path"]]=asset["qc"]["sha256"]
    if ref["holo_assembly"]:
        asset=ref["holo_assembly"]
        file_sha256[asset["path"]]=asset["qc"]["sha256"]
    receipt = dict(system_id=sid,pdb=pdb,screen_sha256=sha(p),verified_utc=now(),records=records,audits=audits,
                   assets=assets,file_sha256=file_sha256,complete_site_configuration_sha256=complete_configuration_digest(root),
                   **({"readback_mismatches": mismatches} if mismatches else {}))
    if check_deadline is not None:
        check_deadline()
    durable_json(old, receipt, compact=True)
    return receipt


def verify_complete_inputs(root):
    cfg=read_json(root/"complete_inputs.json")
    for name, digest in cfg["artifacts"].items():
        if sha(root/name)!=digest:
            raise ValueError(f"complete-site inputs changed: {name}")
    for name, digest in cfg["code"].items():
        if sha(Path(__file__).with_name(name))!=digest:
            raise ValueError(f"complete-site code changed: {name}")
    return cfg


def execute_complete(root,workers=4):
    cfg=verify_complete_inputs(root)
    source=read_json(root/"sources.json")
    meta=read_json(root/"metadata.json")
    outcomes=read_json(root/"discovery_outcomes.json")
    current_decisions(root,required=True)
    jobs=[(root,sid,pdb,source[pdb],meta[pdb],cfg["max_assignments"],cfg["max_assemblies"])
          for sid,pdbs in read_json(root/"complete_pairs.json").items() for pdb in pdbs]
    def readback(job_root,sid,pdb):
        return complete_receipt(job_root,sid,pdb,source,meta,cfg)

    def publish(sid,pdb):
        try:
            return publish_pair(root,sid,pdb,readback)
        except (OSError, ValueError, RuntimeError, KeyError, IndexError) as error:
            folder=site_path(root,sid)/"deliveries"
            folder.mkdir(parents=True,exist_ok=True)
            durable_json(folder/(pdb+".complete-technical.json"),
                         dict(system_id=sid,pdb=pdb,reason=str(error),status="TECHNICAL_COMPLETE_SITE_READBACK"))
            return None
    counts=Counter()
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for job,result in zip(jobs,pool.map(measure_one,jobs,chunksize=1),strict=True):
            counts[result]+=1
            if result=="PASS":
                publish(job[1],job[2])
    index=live_index(root)
    assert len(index["sites"])==len(outcomes)
    durable_json(root/"complete_screen_summary.json",dict(relationships=len(jobs),outcomes=dict(counts)))
    durable_json(root/"controlled_use_index.json",index)
