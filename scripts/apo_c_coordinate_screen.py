"""Screen every accession hit at a fixed Holo site, then rank the qualified copies.

The input directory contains the frozen samples, RCSB entities and validated
revision manifests from the pilot. Each candidate is classified individually.
"""

from __future__ import annotations

import argparse
import json
import os
import tempfile
import re
import resource
import time
import traceback
from collections import Counter, deque
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from itertools import groupby
from apo_c_copy_route import ROUTE, nearby_copy_can_be_measured
from apo_c_component_routes import (
    CONFORMERS, candidate_conformer_route, preparation_allows_conformer_readback, route as component_route,
)
from apo_c_site_run import initialize, query, site_path, writer_lock, outside_xray_scope
from apo_c_use_decisions import UsePolicyError, current_decisions, resolve_publication, verified_view
from holo_archive_runtime import durable_json
from pathlib import Path

import apo_c_autopilot as auto
from apo_c_closed_site import closed_site_evidence
from apo_c_screen_evidence import store_screen_evidence
import apo_c_pair as pair
import apo_c_science as science
import gemmi
import numpy as np
from apo_c_discovery_routes import (
    DEPOSITED_SITE_MODE, EXACT_SEQUENCE_SITE_MODE, PAIR_MODE, deposited_copy_proof, deposited_site, exact_deposited_pair,
    bind_holo_review, entity_route_basis, fixed_holo_chain_site, holo_role_reviews, routed_entity_proof,
)
from apo_c_pilot import now, publish_bytes, read_json, sha, write_json
from apo_c_triplet_regression import residue_index
from holo_source_mapping import assembly_instances


def coordinate_metrics(holo, prepared, structure, obs, alignment):
    hinst = assembly_instances(prepared[1], str(holo["identity"]["assembly"]), prepared[1][0])
    cinst = assembly_instances(structure, str(obs["assembly"]), structure[0])
    ho, _, hr = hinst[holo["binding_instance"]]
    co, _, cr = cinst[obs["instance"]]
    hh, cc = residue_index(hr), residue_index(cr)
    q = t = 0
    mapping = {}
    for number, op in re.findall(r"(\d+)([MID])", alignment["cigar"]):
        n = int(number)
        if op == "M":
            mapping.update((q + i, t + i) for i in range(1, n + 1))
        q += n if op in "MI" else 0
        t += n if op in "MD" else 0
    if any(mapping.get(r["holo_label_seq"]) != r["candidate_label_seq"] for r in obs["mapped_site"]):
        raise ValueError("deposited site mapping differs from alignment")

    def alpha(res, operator):
        atoms = [a for a in res if a.name == "CA" and a.occ > 0]
        if not atoms:
            return None
        atom = min(atoms, key=lambda a: (-a.occ, a.altloc))
        return pair.atom_pos(atom, operator)

    hxyz, cxyz, indices = [], [], []
    for n, m in sorted(mapping.items()):
        if n not in hh or m not in cc or hh[n][1].name != cc[m][1].name:
            continue
        x, y = alpha(hh[n][1], ho), alpha(cc[m][1], co)
        if x is not None and y is not None:
            hxyz.append(x)
            cxyz.append(y)
            indices.append(n)
    hxyz, cxyz = np.array(hxyz), np.array(cxyz)
    target_positions = {r["holo_label_seq"] for r in obs["mapped_site"]}
    ip = [i for i, n in enumerate(indices) if n in target_positions]
    out = {
        "chain_ca_count": len(indices),
        "pocket_ca_count": len(ip),
        "pocket_total": len(target_positions),
        "altloc_policy": "positive-occupancy CA with greatest occupancy, label as deterministic tie break",
    }
    if len(ip) < 3 or any(
        np.linalg.matrix_rank(points[ip] - points[ip].mean(0)) < 2 for points in (hxyz, cxyz)
    ):
        return out
    rot, shift, chain_rmsd = pair.align_coordinates(hxyz, cxyz)
    displacements = np.linalg.norm(hxyz[ip] @ rot + shift - cxyz[ip], axis=1)
    values = []
    for i, d in zip(ip, displacements):
        n = indices[i]
        m = mapping[n]
        hc, hr0 = hh[n]
        ac, ar = cc[m]
        values.append(
            {
                "holo_chain": hc,
                "holo_seq": str(hr0.seqid),
                "apo_chain": ac,
                "apo_seq": str(ar.seqid),
                "residue": hr0.name,
                "holo_label_seq": n,
                "apo_label_seq": m,
                "ca_displacement_A": round(float(d), 4),
            }
        )
    # An independent measurable descriptor of pocket density, not used for ordering.
    pocket_b = [
        a.b_iso
        for n in target_positions
        for a in cc[mapping[n]][1]
        if a.name == "CA" and a.occ > 0 and a.b_iso > 0
    ]
    chain_b = [
        a.b_iso for _, res in cc.values() for a in res if a.name == "CA" and a.occ > 0 and a.b_iso > 0
    ]
    return out | {
        "chain_fit_rmsd_A": round(chain_rmsd, 4),
        "pocket_after_chain_fit_A": round(float(np.sqrt(np.mean(displacements**2))), 4),
        "pocket_after_pocket_fit_A": round(pair.align_coordinates(hxyz[ip], cxyz[ip])[2], 4),
        "mean_pocket_ca_B_over_chain_mean": round(float(np.mean(pocket_b) / np.mean(chain_b)), 5)
        if pocket_b and chain_b
        else None,
        "per_residue": values,
        "largest": max(values, key=lambda v: v["ca_displacement_A"]),
    }


def numeric(block, tag):
    value = block.find_value(tag)
    try:
        n = float(value)
        return n if np.isfinite(n) and n > 0 else None
    except (TypeError, ValueError):
        return None


def order_key(copy):
    a = copy["alignment"]
    return (
        0 if copy["construct"] == "IDENTICAL" else 1,
        -round(min(a["query_coverage"], a["candidate_coverage"]), 2),
        round(copy["resolution_A"], 1) if copy["resolution_A"] is not None else 999.0,
    )


def alias_mappings(block, label, mappings):
    # binding_instances[2] is the assembly operator. Entity identity is deposited per label_asym.
    entity_ids = {str(e) for a, e in block.find("_struct_asym.", ["id", "entity_id"]) if a == label}
    if len(entity_ids) != 1:
        raise ValueError(f"Holo chain {label} has no unique deposited entity")
    entity = entity_ids.pop()
    rows = [m for m in mappings if m["struct_asym_id"] == label and str(m["entity_id"]) == entity]
    if not rows:
        raise ValueError(f"no SIFTS mapping for deposited chain {label} entity {entity}")
    return rows


@lru_cache(maxsize=12)
def prepare(root, system_id):
    entry = next(x for x in read_json(root / "sample.json") if x["case"]["id"] == system_id)
    case = entry["case"].copy()
    run = read_json(root / "run.json")
    case.update(auto.read_holo_role(run["catalog"], case))
    holo, prepared = auto.prepare_holo(case)
    if prepared is None:
        raise ValueError("Holo geometry unavailable")
    bind_holo_review(holo, holo_role_reviews(root, run).get(system_id))
    route = query(root, system_id)
    canonical = route["accession"]
    if canonical != entry["accession"]:
        raise ValueError("frozen and retrieved accessions differ")
    if "entity_route_basis" in route:
        holo["has_frozen_entity_routes"] = True
    exact_sequence = route.get("identity_mode") == EXACT_SEQUENCE_SITE_MODE
    if sequence_route := route.get("exact_sequence_route", route if exact_sequence else None):
        proof = fixed_holo_chain_site(holo,prepared,require_reference=False)
        if (proof is None or proof != sequence_route.get("fixed_deposited_site")
                or (sequence_route["system_id"], sequence_route["holo"]) != (system_id,case["pdb"])):
            raise ValueError("frozen exact sequence route disagrees with the Holo original")
        holo["exact_sequence_site_discovery"] = proof
    if "fixed_deposited_site" in route or route.get("identity_mode") == DEPOSITED_SITE_MODE:
        proof = fixed_holo_chain_site(holo,prepared,require_reference=not exact_sequence)
        if (proof is None or proof != route.get("fixed_deposited_site")
                or (not exact_sequence and proof["accession"] != canonical)):
            raise ValueError("frozen deposited-chain proof disagrees with the Holo original")
        holo["fixed_site_discovery"] = {
            "site": proof,
            "recovered_mapping": route.get("identity_mode") in (DEPOSITED_SITE_MODE, EXACT_SEQUENCE_SITE_MODE),
            "sequence_supplement_entities": route.get("sequence_supplement_entities", []),
        }
    if route.get("identity_mode") == PAIR_MODE:
        proof = deposited_site(holo, prepared, route["mapping"]["mappings"])
        if proof is None or canonical in prepared[4]:
            raise ValueError("Holo chain and pocket do not support the frozen comparison route")
        holo["identity_reconciliation"] = dict(mode=PAIR_MODE, query_accession=canonical, **proof)
    elif canonical not in prepared[4] and not exact_sequence:
        alias = read_json(root / "identity" / f"{canonical}.json")
        binding = case["identity"]["binding_instances"][0]
        records = alias_mappings(prepared[0], binding[1], route["mapping"]["mappings"])
        covered = {
            n
            for m in records
            for n in range(m["start"]["residue_number"], m["end"]["residue_number"] + 1)
        }
        if (
            alias["primary"] != canonical
            or not prepared[4]
            or not set(prepared[4]) <= set(alias["secondary"])
            or not set(prepared[3]) <= covered
        ):
            raise ValueError("Holo alias and site not supported by UniProt and SIFTS")
        holo["identity_reconciliation"] = {
            "deposited": prepared[4],
            "canonical": canonical,
            "receipt": alias["receipt"],
            "entity_id": str(records[0]["entity_id"]),
            "label_asym_id": binding[1],
            "site_span_in_sifts": sorted(prepared[3]),
        }
        # Exact per-residue correspondence is still checked on the structures.
        prepared = (*prepared[:4], [canonical])
    return case, holo, prepared


def entity_outside_site(block, accession, footprint, ent, entity_rows, refs):
    """An exclusion requires a complete, unambiguous deposited mapping on every chain."""
    coverage = []
    entity_acc = {
        str(refs["pdbx_db_accession"][i])
        for i, key in enumerate(refs.get("entity_id", []))
        if str(key) == ent and str(refs["db_name"][i]).upper() in {"UNP", "UNIPROT"}
    }
    if entity_acc != {accession}:
        return None
    indices = [i for i, key in enumerate(entity_rows.get("entity_id", [])) if str(key) == ent]
    if len(indices) != 1:
        return None
    i = indices[0]
    chain_list = str(entity_rows["pdbx_strand_id"][i] or "").split(",")
    sequence = "".join(str(entity_rows["pdbx_seq_one_letter_code_can"][i] or "").split())
    if not sequence or not sequence.isalpha() or not chain_list:
        return None
    positions = set(range(1, len(sequence) + 1))
    for ch in chain_list:
        author = ch.strip()
        segments = pair.reference_segments(block, accession, author)
        if not segments or any(j < i or i < 1 or k < 1 or j - i != l - k for i, j, k, l in segments):
            return None
        ref = pair.reference_positions(block, accession, author)
        tags = pair.deposited_tag_positions(block, accession, author)
        if not ref or not positions <= ref.keys() | tags or not ref.keys() <= positions:
            return None
        if any(min(ref) <= n <= max(ref) for n in positions - ref.keys()):
            return None
        if footprint.intersection(ref.values()):
            return None
        coverage.append(
            {
                "entity": ent,
                "author_chain": author,
                "length": len(sequence),
                "expression_tag_or_initiator_positions": sorted(positions - ref.keys()),
                "reference_segments": segments,
            }
        )
    return coverage


def entity_domain_proof(holo, prepared, pdb, entity_ids, source):
    if len(prepared[4]) != 1:
        return None
    accession = prepared[4][0]
    site = holo["site_residues"]
    authors = {item["author_chain"] for item in site}
    if len(authors) != 1:
        return None
    holo_ref = pair.reference_positions(prepared[0], accession, next(iter(authors)))
    if not all(item["label_seq"] in holo_ref for item in site):
        return None
    footprint = {holo_ref[item["label_seq"]] for item in site}
    path, digest, size, version = source["source"]
    if size > 20_000_000:
        return None
    block = gemmi.cif.read(path).sole_block()
    if pair.revision(block, pdb)[0] != version or sha(Path(path)) != digest:
        raise ValueError("candidate source differs from its fixed revision")
    entity_rows = block.get_mmcif_category("_entity_poly.")
    refs = block.get_mmcif_category("_struct_ref.")
    coverage, excluded, reconciled = [], [], {}
    for identifier in entity_ids:
        entity = identifier.split("_")[-1]
        matched = entity_outside_site(block, accession, footprint, entity, entity_rows, refs)
        if matched:
            row = entity_rows["entity_id"].index(entity)
            seq = "".join(entity_rows["pdbx_seq_one_letter_code_can"][row].split())
            span = pair.exact_construct_containment(prepared[2], seq, [item["label_seq"] for item in site])
            if span:
                # Only pass sequence evidence forward after both fixed sources
                # independently contradict the candidate's reference spans.
                reconciled[identifier] = span
                continue
            excluded.append(identifier)
            coverage.extend(matched)
    if not excluded and not reconciled:
        return None
    return {
        "pdb": pdb,
        "accession": accession,
        "holo_source_sha256": holo["source_sha256"],
        "candidate_source_sha256": digest,
        "revision": version,
        "holo_site_uniprot": sorted(footprint),
        "candidate_chains": coverage,
        "disjoint_entities": excluded,
        "sequence_span_overrides": reconciled,
    }


def disjoint_reference_domain(holo, prepared, pdb, entity_ids, source):
    """Whole-entry predicate retained for callers auditing historical receipts."""
    proof = entity_domain_proof(holo, prepared, pdb, entity_ids, source)
    return proof if proof and set(proof["disjoint_entities"]) == set(entity_ids) else None


def large_site_motion_observed(prepared, candidate_block, entity, observation):
    """Preserve a measured corresponding conformation without licensing empty-site use."""
    decision = observation["decision"]
    rmsd = decision.get("local_ca_rmsd_A")
    if (rmsd is None or not np.isfinite(rmsd) or rmsd < 2.0
            or decision["identity_basis"] != "SIFTS_CHAIN"
            or decision.get("unknown_holo_positions") or decision.get("occupied_subsites")
            or decision.get("covalent_site_links") or decision.get("incomplete_site_altloc_positions")
            or decision.get("holo_site_altloc_positions") or decision.get("candidate_site_altloc_positions")
            or "ALTERNATE_CONFORMATIONS_REQUIRE_REVIEW" in decision["reasons"]
            or "SITE_MODIFICATION_OR_COVALENT_CONTEXT" in decision["reasons"]
            or decision["site_observation"]["status"] not in {
                "OBSERVED_NO_COMPETING_OCCUPANCY", "UNRESOLVED",
            } or len(entity.get("common_uniprot", ())) != 1):
        return None
    site = observation["mapped_site"]
    holo_authors = {row["author_chain"] for row in prepared[3].values()}
    if (len(holo_authors) != 1 or decision["local_alignment_ca_count"] != len(site)
            or {row["holo_label_seq"] for row in site} != set(prepared[3])):
        return None
    accession, = entity["common_uniprot"]
    hpos = pair.reference_positions(prepared[0], accession, next(iter(holo_authors)))
    cpos = pair.reference_positions(candidate_block, accession, observation["author_chain"])
    register = []
    for row in site:
        h, c = row["holo_label_seq"], row["candidate_label_seq"]
        if (h not in hpos or hpos[h] != cpos.get(c) or not row.get("same_residue_component")
                or not row.get("observed_positive_heavy_atoms") or row.get("missing_relative_holo_heavy_atoms")):
            return None
        register.append([h, c, hpos[h]])
    if not register or len({r[2] for r in register}) != len(register):
        return None
    return {
        "scope": "corresponding_residues_with_large_local_motion",
        "assembly": observation["assembly"], "model": observation["model"], "instance": observation["instance"],
        "accession": accession, "residue_register": sorted(register), "pocket_ca_rmsd_A": rmsd,
        "construct_status": decision["construct_comparison"]["status"],
        "screen_reasons": decision["reasons"],
        "target_space_occupancy": "UNRESOLVED", "standard_delivery_licensed": False,
    }


def examine(root, system_id, pdb, entities, source, metadata, prefilter_domain, out, *, max_assembly_instances=128):
    initial = time.monotonic()
    cpu = time.process_time()
    result = {
        "holo": system_id.split(":")[1],
        "system_id": system_id,
        "pdb": pdb,
        "entities": entities,
        "copies": [],
    }
    methods = [row.get("method") for row in metadata.get("exptl") or [] if row]
    relevant = list(entities)
    if outside_xray_scope(metadata):
        result.update(status="SCOPE", reasons=["METHOD_OUTSIDE_THIS_XRAY_PILOT"])
    elif source.get("origin") == "holo_scope_deferred":
        result.update(status="REVIEW", reasons=["HOLO_TARGET_PARTIAL_OR_COMPLEX"],
                      holo_scope_blockers=source["holo_scope_blockers"])
    elif not source.get("source"):
        if source.get("origin") == "source_validation_failed":
            result.update(status="TECHNICAL", reasons=["FIXED_SOURCE_VALIDATION_FAILED"],
                          source_error=source["source_error"])
        elif source.get("origin") == "network_revision_budget_exhausted":
            result.update(status="TECHNICAL", reasons=["NETWORK_REVISION_BUDGET_EXHAUSTED"])
        elif source.get("origin") == "archive_slot_queue_exhausted":
            result.update(status="TECHNICAL", reasons=["ARCHIVE_SLOT_QUEUE_EXHAUSTED"])
        else:
            result.update(status="TECHNICAL", reasons=["PINNED_ORIGINAL_UNAVAILABLE"])
    else:
        case, holo, prepared = prepare(root, system_id)
        proof = entity_domain_proof(holo, prepared, pdb, entities, source) if prefilter_domain else None
        if proof:
            write_json(out / "domain.json", proof)
            relevant = [e for e in entities if e not in proof["disjoint_entities"]]
            result["disjoint_entities"] = proof["disjoint_entities"]
        result["receptor_entities"] = relevant
        if not relevant:
            result.update(status="EXCLUDE_DOMAIN", reasons=["TARGET_DOMAIN_ABSENT_FROM_CONSTRUCT"])
    if "status" not in result:
        config = read_json(root / "run.json")
        cfg = {
            "max_compressed_bytes": 20000000,
            "max_asymmetric_unit_atoms": 200000,
            "max_assembly_instances": max_assembly_instances,
            "review_native_ends": config.get("review_native_ends", False),
            "sifts_candidate_cache": config.get("sifts_candidate_cache"),
        }
        if proof and proof["sequence_span_overrides"]:
            cfg["sequence_span_overrides"] = proof["sequence_span_overrides"]
        origins = {"RCSB": {"source_rows": [{"entity": x} for x in relevant]}}
        fixed = (source["revision"], tuple(source["source"]), source["origin"], source["receipt"])
        fixed_discovery = holo.get("fixed_site_discovery", {})
        fixed_site = fixed_discovery.get("site")
        fixed_entities = set(relevant) & set(fixed_discovery.get("sequence_supplement_entities", []))
        if fixed_discovery.get("recovered_mapping"):
            fixed_entities = set(relevant)
        has_entity_routes = holo.get("has_frozen_entity_routes",False)
        if has_entity_routes:
            route = query(root, system_id)
            basis = {key:entity_route_basis(route,pdb,key.split("_",1)[1]) for key in relevant}
            fixed_entities = {key for key, paths in basis.items() if "accession" not in paths}
            result["entity_route_basis"] = basis
        if fixed_entities:
            cfg["verify_fixed_identity_entities"] = {e.split("_", 1)[1] for e in fixed_entities}
        ev = auto.inspect_candidate(root, case, prepared, pdb, origins, cfg, original=fixed)
        mapping_error = ev.get("candidate_sifts_error")
        if mapping_error and not fixed_entities and not any(
                e.get("common_uniprot") for e in ev.get("entities", [])):
            result.update(status="TECHNICAL", reasons=["CANDIDATE_MAPPING_FETCH_FAILED"],
                          error=ev["candidate_sifts_error"])
            result.update(store_screen_evidence(out, ev, compress=config.get("compress_screen_evidence", False)))
            result["cpu_s"] = time.process_time() - cpu
            result["wall_s"] = time.monotonic() - initial
            return result
        if not has_entity_routes:
            route = query(root, system_id)
        strict_site = holo.get("identity_reconciliation", {}).get("mode") == PAIR_MODE
        extras = set(route.get("sequence_supplement_entities", []))
        if has_entity_routes and ev.get("entities"):
            block = gemmi.cif.read(source["source"][0]).sole_block()
            for entity in ev["entities"]:
                for observation in entity.get("assembly_observations", []):
                    if observation.get("status") != "ACTUAL_CONTACTS_MEASURED":
                        continue
                    proof, basis = routed_entity_proof(root,route,holo,prepared,block,pdb,entity,observation)
                    observation["entity_identity_route"] = basis
                    if "accession" not in basis["bases"]:
                        observation["deposited_identity_proof"] = proof
        elif (strict_site or extras or fixed_entities) and ev.get("entities"):
            hsite = deposited_site(holo, prepared, route["mapping"]["mappings"])
            block = gemmi.cif.read(source["source"][0]).sole_block()
            for entity in ev["entities"]:
                entity_key = pdb + "_" + str(entity["entity_id"])
                if not strict_site and entity_key not in extras | fixed_entities:
                    continue
                for observation in entity.get("assembly_observations", []):
                    if observation.get("status") != "ACTUAL_CONTACTS_MEASURED":
                        continue
                    if entity_key in fixed_entities:
                        proof = exact_deposited_pair(fixed_site, block, entity["entity_id"], observation,
                                                     allow_other_accession=entity_key in extras, run=root)
                    else:
                        proof = deposited_copy_proof(root, prepared, hsite, block, entity, observation) if hsite else None
                    observation["deposited_identity_proof"] = proof
        routing = config.get("route_complete_nearby_copies", False)
        component_mode = config.get("component_route")
        if component_mode not in (None, "cofactor", "mixed"):
            raise ValueError("unrecognized ordinary component route")
        peripheral = config.get("review_peripheral_nonpolymer", False)
        context_review = config.get("review_peripheral_context", False)
        decision = science.decide_candidate(holo, prepared, ev, coordinate_site=True,
                                            review_peripheral_nonpolymer=peripheral,
                                            review_peripheral_context=context_review,
                                            review_site_variants=config.get("review_site_variants",False))
        ev["scientific_decision"] = decision
        observations = [
            (e, o) for e in ev.get("entities", []) for o in e.get("assembly_observations", [])
        ]
        potentially_mobile = [(e, o) for e, o in observations if
                              (o["decision"].get("local_ca_rmsd_A") or 0) >= 2.0]
        if potentially_mobile:
            fixed_block = gemmi.cif.read(source["source"][0]).sole_block()
            qualified_motion = [(o, fact) for e, o in potentially_mobile
                                if (fact := large_site_motion_observed(prepared, fixed_block, e, o))]
            if qualified_motion and config.get("measure_closed_site"):
                fixed_structure = gemmi.make_structure_from_block(fixed_block)
                assemblies = {}
                for o, fact in qualified_motion:
                    if o["assembly"] not in assemblies:
                        assemblies[o["assembly"]] = assembly_instances(
                            fixed_structure, str(o["assembly"]), fixed_structure[0], include_water=False)
                    if closure := closed_site_evidence(holo, prepared, fixed_block, fixed_structure, o, fact,
                                                       assemblies[o["assembly"]]):
                        fact["receptor_closure_evidence"] = closure
            motion = [fact for _, fact in qualified_motion]
            if motion:
                result["observed_conformation_evidence"] = motion
        reasons = Counter(r for _, o in observations for r in set(o["decision"]["reasons"]))
        status = decision["status"]
        conformers = config.get("review_candidate_conformers", False)
        if routing or component_mode or conformers:
            experiment = decision["candidate_experiment"]
            conflict = experiment["status"] == "CONFLICT" or experiment.get("preparation_conflicts_or_unresolved_additions")
            for _, observation in observations:
                if routing and nearby_copy_can_be_measured(
                        observation, allow_three_anchor=config.get("review_three_anchor_neighbor", False)):
                    observation["readback_route"] = ROUTE
                elif conformers and preparation_allows_conformer_readback(experiment) and candidate_conformer_route(observation):
                    observation["readback_route"] = CONFORMERS
                elif component_mode and not conflict:
                    if proposed := component_route(observation, component_mode):
                        observation["readback_route"] = proposed
            if any(o.get("readback_route") for _, o in observations):
                decision["coordinate_readback_eligible"] = True
                status = "SUPPORTED_RESEARCH_PAIR"
            result["copy_initial_screen"] = [
                dict({k: o.get(k) for k in ("assembly", "model", "instance", "label_asym", "author_chain")},
                     entity=e.get("entity_id"), initial_status=o["decision"]["status"],
                     reasons=o["decision"]["reasons"], readback_route=o.get("readback_route"),
                     direct_delivery_eligible=o["decision"]["delivery_eligible"],
                     observed=o["decision"].get("site_observation"),
                     mapped_residues=len(o.get("mapped_site", [])),
                     missing_positions=o["decision"].get("unknown_holo_positions"),
                     identity_basis=o["decision"].get("identity_basis"),
                     construct=o["decision"].get("construct_comparison"),
                     **({"peripheral_component_diagnostics": o["decision"]["peripheral_component_diagnostics"]}
                        if "peripheral_component_diagnostics" in o["decision"] else {}))
                for e, o in observations]
        if status == "SUPPORTED_RESEARCH_PAIR":
            block = gemmi.cif.read(source["source"][0]).sole_block()
            structure = gemmi.make_structure_from_block(block)
            for e, o in observations:
                dec = o["decision"]
                routed = o.get("readback_route")
                if not dec["delivery_eligible"] and not routed:
                    continue
                if not routed and dec["site_observation"]["status"] != "OBSERVED_NO_COMPETING_OCCUPANCY":
                    raise ValueError("inconsistent delivery status")
                alignment = e["sequence_alignment"]
                metrics = coordinate_metrics(holo, prepared, structure, o, alignment)
                actual_res = numeric(block, "_refine.ls_d_res_high") or numeric(
                    block, "_reflns.d_resolution_high"
                )
                result["copies"].append(
                    dict(
                        assembly=o["assembly"],
                        model=o["model"],
                        instance=o["instance"],
                        entity=e["entity_id"],
                        label=o["label_asym"],
                        author_chain=o["author_chain"],
                        construct=dec["construct_comparison"]["status"],
                        alignment={k: alignment[k] for k in ("query_coverage", "candidate_coverage")},
                        resolution_A=actual_res,
                        R_free=numeric(block, "_refine.ls_R_factor_R_free"),
                        geometry=metrics,
                        method=methods,
                        **({"entity_identity_route":o["entity_identity_route"]}
                           if "entity_identity_route" in o else {}),
                        **({"readback_route": routed} if routed else {}),
                    )
                )
            result["copies"].sort(key=lambda c: (bool(c.get("readback_route")), order_key(c),
                                                  str(c["assembly"]), c["instance"]))
            result["rank_components"] = list(order_key(result["copies"][0]))
            result["author_annotation"] = decision["candidate_experiment"]["status"]
        result["observation_counts"] = dict(Counter(o["decision"]["status"] for _, o in observations))
        result["copy_technical_gaps"] = result["observation_counts"].get("TECHNICAL_GAP", 0)
        if mapping_error:
            result["mapping_error"] = mapping_error
            result["copy_technical_gaps"] = max(1, result["copy_technical_gaps"])
            reasons["CANDIDATE_MAPPING_FETCH_FAILED"] += 1
            if status != "SUPPORTED_RESEARCH_PAIR":
                status = "TECHNICAL_GAP"
        # When only a subset of RCSB entities is observable, absence on the remaining
        # entities cannot establish a scientific exclusion for the entire PDB entry.
        unknown_entity = any(not e.get("assembly_observations") for e in ev.get("entities", []))
        result["status"] = {
            "SUPPORTED_RESEARCH_PAIR": "PASS",
            "SCIENTIFIC_EXCLUSION": "EXCLUDE",
            "TECHNICAL_GAP": "TECHNICAL",
            "REVIEW": "REVIEW",
        }[status]
        if result["status"] == "EXCLUDE" and (
            unknown_entity or {pdb + "_" + str(e["entity_id"]) for e in ev.get("entities", [])} != set(relevant)
        ):
            result["status"] = "REVIEW"
            reasons["UNASSESSED_MATCHING_ENTITY"] += 1
        if not reasons:
            reasons.update(
                decision.get("reasons")
                or [e.get("status", "NO_OBSERVATION") for e in ev.get("entities", [])]
                or [ev["status"]]
            )
        result["reasons"] = dict(reasons)
        result.update(store_screen_evidence(out, ev, compress=config.get("compress_screen_evidence", False)))
    result["cpu_s"] = time.process_time() - cpu
    result["wall_s"] = time.monotonic() - initial
    result["peak_worker_rss_kib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return result


def _retry_assembly(parent_pid, job, destination, limit):
    from apo_c_site_fetch import exit_with_controller

    exit_with_controller(parent_pid)
    result = examine(*job[:7], destination, max_assembly_instances=limit)
    durable_json(destination / "retry.json", result)


def retry_capacity(job, prior, folder, attempts, seconds):
    """One bounded retry. Only the parent publishes a complete measurement."""
    import multiprocessing
    from apo_screen_holds import screen_issues

    if (not seconds or prior["status"] != "TECHNICAL" or prior.get("copies")
            or screen_issues(folder, prior) != ["assembly_capacity"]):
        return prior, folder
    limit = 256
    if len(job) > 7 and job[7] != 128:
        return prior, folder
    destination = Path(tempfile.mkdtemp(prefix="capacity-", dir=attempts))
    durable_json(folder / "initial_capacity.json", prior)
    worker = multiprocessing.get_context("spawn").Process(
        target=_retry_assembly, args=(os.getpid(), job, destination, limit))
    worker.start()
    try:
        worker.join(seconds)
        if worker.is_alive():
            return dict(prior, capacity_retry="TIMEOUT"), folder
        if worker.exitcode:
            return dict(prior, capacity_retry="WORKER_ERROR"), folder
        result = read_json(destination / "retry.json")
        if (result["system_id"], result["pdb"]) != tuple(job[1:3]):
            raise ValueError("capacity retry returned a different candidate")
        result["capacity_retry"] = "MEASURED"
        result["capacity_limit"] = limit
        result["initial_capacity_attempt"] = folder.name
        result["initial_capacity_sha256"] = sha(folder / "initial_capacity.json")
        return result, destination
    finally:
        if worker.is_alive():
            worker.terminate()
            worker.join(2)
            if worker.is_alive():
                worker.kill()
                worker.join()
        worker.close()


def screen(job):
    root, case_id, pdb = job[:3]
    # A surviving worker from an interrupted controller may still finish this exact pair.
    with writer_lock(site_path(root, case_id) / "attempts" / pdb / ".writer.lock"):
        return screen_locked(job)


def screen_locked(job):
    def effective(raw):
        if raw['status'] != 'PASS':
            return raw['status']
        decisions = current_decisions(root)
        identity = prepare(root, case_id)[1]['identity'] if case_id in decisions.rules else None
        return decisions.screen(raw, identity)['status']

    root, case_id, pdb, entities, source, meta, prefilter, *assembly_budget = job
    site = site_path(root, case_id)
    location = site / "screen" / pdb
    attempts = site / "attempts" / pdb
    attempts.mkdir(parents=True, exist_ok=True)
    fixed = source.get("source")
    key = dict(system_id=case_id, pdb=pdb, revision=source["revision"],
               source_sha256=fixed[1] if fixed else None, entities=sorted(entities), prefilter=prefilter)
    if assembly_budget:
        key["max_assembly_instances"] = assembly_budget[0]
    retry_seconds = int(os.getenv("APO_ASSEMBLY_RETRY_SECONDS", "0"))
    if not 0 <= retry_seconds <= 600:
        raise ValueError("invalid assembly retry duration")
    if retry_seconds:
        key["assembly_retry_seconds"] = retry_seconds
    if source.get("origin") == "holo_scope_deferred":
        key["holo_scope_blockers"] = source["holo_scope_blockers"]
    if location.is_symlink():
        prior = read_json(location / "screen.json")
        if prior["system_id"] != case_id or prior["pdb"] != pdb:
            raise ValueError(f"cached result does not belong to {case_id} {pdb}")
        previous = prior["input"]
        if previous.get("assembly_retry_seconds", 0) != retry_seconds:
            raise ValueError("assembly retry settings changed")
        if any(previous[k] != v for k, v in key.items() if k != "source_sha256"):
            raise ValueError(f"pinned input changed for {case_id} {pdb}")
        if previous["source_sha256"] and previous["source_sha256"] != key["source_sha256"]:
            if source.get("origin") != "source_validation_failed":
                raise ValueError(f"pinned input changed for {case_id} {pdb}")
            # Keep the exact screening receipt and its verified timestamp. Until the
            # original is restored, block consumers on the same receipt fingerprint.
            delivery = site / "deliveries" / (pdb + ".technical.json")
            durable_json(delivery, dict(status="RETRYABLE_TECHNICAL", reason="FIXED_SOURCE_VALIDATION_FAILED",
                system_id=case_id, pdb=pdb, screen_sha256=sha(location / "screen.json"),
                source_error=source["source_error"], updated_utc=now()))
            return case_id, pdb, "TECHNICAL"
        if previous == key and prior["status"] != "TECHNICAL" and not prior.get("copy_technical_gaps"):
            return case_id, pdb, effective(prior)
    out = Path(tempfile.mkdtemp(prefix="attempt-", dir=attempts))
    try:
        result = examine(*job[:7], out, **({"max_assembly_instances": assembly_budget[0]} if assembly_budget else {}))
    except Exception as ex:
        result = dict(holo=case_id.split(":")[1], system_id=case_id, pdb=pdb, status="TECHNICAL", copies=[],
                      reasons=["MEASUREMENT_ERROR"], error=repr(ex), trace=traceback.format_exc())
    if retry_seconds:
        result, out = retry_capacity(job, result, out, attempts, retry_seconds)
    result["input"] = key
    # This is the authoritative current attempt. Compact its JSON before
    # hashing and publishing it, so old and new readers both use screen.json.
    payload = json.dumps(result, ensure_ascii=False, separators=(",", ":")) + "\n"
    publish_bytes(out / "screen.json", payload.encode("utf8"))
    # A killed worker can leave an unpublished attempt. Only a complete attempt becomes current.
    tmp = location.parent / ("." + pdb + "-" + out.name)
    tmp.symlink_to(os.path.relpath(out, location.parent), target_is_directory=True)
    os.replace(tmp, location)
    return case_id, pdb, effective(result)


def rank_sites(root, samples, counts, online=False, *, require_independent_first=False):
    decisions = resolve_publication(root)[1] if online else current_decisions(root)
    cfg = read_json(root / "run.json")
    routing = cfg.get("route_complete_nearby_copies") or cfg.get("component_route")
    result = {}
    for sample in samples:
        case = sample["case"]
        sid = case["id"]
        records = [read_json(p) for p in sorted((site_path(root, sid) / "screen").glob("*/screen.json"))]
        if ({r["pdb"] for r in records} != set(query(root, sid)["entities"])
                or any(r["system_id"] != sid for r in records)):
            raise ValueError(f"incomplete or foreign screens for {sid}")
        qualified = []
        for record in records:
            if record["status"] != "PASS":
                continue
            record = decisions.screen(record, case["identity"])
            if not record["copies"]:
                continue
            if online:
                pdb = record["pdb"]
                site = site_path(root, sid)
                folder = site / "deliveries"
                fingerprint = sha(site / "screen" / pdb / "screen.json")
                success, rejected = (folder / (pdb + suffix) for suffix in (".verified.json", ".rejected.json"))
                technical = folder / (pdb + '.technical.json')
                if technical.is_file() and read_json(technical).get('screen_sha256') == fingerprint:
                    continue
                raw_receipt = read_json(success) if success.is_file() else None
                if raw_receipt is None or raw_receipt.get("screen_sha256") != fingerprint:
                    if rejected.is_file() and read_json(rejected).get("screen_sha256") == fingerprint:
                        continue
                    raise ValueError(f"missing delivery result for {sid} {pdb}")
                if decisions.binding is not None or require_independent_first:
                    key = ("assembly", "model", "instance")
                    try:
                        view = verified_view(root, sid, pdb, require_independent=require_independent_first)
                    except FileNotFoundError:
                        if resolve_publication(root)[0] == root.resolve():
                            raise
                        continue
                    except UsePolicyError as error:
                        if error.reason != "PAIR_READBACK_RETRYABLE":
                            raise
                        continue
                    if view["screen_sha256"] != fingerprint:
                        continue
                    eligible = {tuple(row["apo_observation"][k] for k in key) for row in view["records"]}
                    record["copies"] = [copy for copy in record["copies"] if tuple(copy[k] for k in key) in eligible]
                    if not record["copies"]:
                        continue
            best = record["copies"][0]
            components = order_key(best)
            record["rank_components"] = ([int(bool(best.get("readback_route")))] if routing else []) + list(components)
            qualified.append(record)
        qualified.sort(key=lambda r: (r["rank_components"], r["pdb"]))
        ranked = []
        for key, group in groupby(qualified, key=lambda r: r["rank_components"]):
            tied = list(group)
            rank = len(ranked) + 1
            ranked.extend(dict(rank=rank, tie=len(tied), pdb=r["pdb"], key=key,
                               best_copy=r["copies"][0]["instance"], best_assembly=r["copies"][0]["assembly"])
                          for r in tied)
        result[sid] = ranked
    durable_json(root / "site_ranking.json", result)
    durable_json(root / "ranking.json", {s.split(":")[1] if counts[s.split(":")[1]] == 1 else s: v
                                         for s, v in result.items()})
    return result


def run_screen(root, workers, prefilter, online=False, fetch_workers=2, max_attempts=2, deadline=30,
               cache_runs=None, cache_before=None, priority=True, *, resume=False, rounds=False, async_delivery=False,
               release_retry_slot=False, defer_ineligible_holo=False, max_assembly_instances=128,
               require_use_policy=False, resolve_sealed_originals=False, shared_fetch_root=None,
               require_independent_first=False, network_revision_limit=None, log_worker_metadata=False,
               delivery_workers=1):
    if online:
        # Check the complete worker/export bundle before creating run state.
        from apo_c_site_fetch import validate_online_bundle
        validate_online_bundle()
    binding = current_decisions(root, required=require_use_policy).binding
    (root / "use_policy.technical.json").unlink(missing_ok=True)
    sources = read_json(root / "sources.json")
    meta = read_json(root / "metadata.json")
    if resolve_sealed_originals:
        if online:
            raise ValueError("sealed-only source resolution does not allow coordinate downloads")
        from apo_c_site_sources import resolve_local_sources

        configured = read_json(root / "run.json")["catalog"]
        source_inputs = dict(input_sha256=sha(root / "sources.json"), metadata_sha256=sha(root / "metadata.json"),
                             catalog=configured, cache_runs=str(cache_runs.resolve()) if cache_runs else None,
                             cache_before=cache_before)
        receipt = root / "local_source_resolution.json"
        resolved = root / "resolved_sources.json"
        if receipt.is_file():
            prior = read_json(receipt)
            if prior["inputs"] != source_inputs or prior["resolved_sha256"] != sha(resolved):
                raise ValueError("registered local source resolution changed")
            sources = read_json(resolved)
            from apo_c_site_sources import check_original
            for pin in sources.values():
                if pin.get("source"):
                    check_original(pin, pin["source"])
                    if pin.get("receipt_sha256") and sha(Path(pin["receipt"])) != pin["receipt_sha256"]:
                        raise ValueError(f"source receipt changed for {pin['pdb']}")
        else:
            sources, details, elapsed = resolve_local_sources(
                root, sources, meta, configured, workers=workers, cache_runs=cache_runs, before=cache_before)
            durable_json(resolved, sources)
            durable_json(receipt, dict(inputs=source_inputs, resolved_sha256=sha(resolved),
                                      lookup_seconds=elapsed, candidate_sources=details))
    samples = read_json(root / "sample.json")
    counts = initialize(root, samples, meta, sources, prefilter)
    policy_path = root / "online_policy.json"
    status_path = root / "online_status.json"
    pause_path = root / "pause.request.json"
    if online:
        policy = dict(workers=workers, prefilter=prefilter, fetch_workers=fetch_workers, max_attempts=max_attempts,
                      deadline=deadline, cache_runs=str(cache_runs.resolve()) if cache_runs else None,
                      cache_before=cache_before, priority=priority)
        for name, enabled in (("rounds", rounds), ("async_delivery", async_delivery), ("release_retry_slot", release_retry_slot),
                              ("defer_ineligible_holo", defer_ineligible_holo)):
            if enabled:
                policy[name] = True
        if delivery_workers != 1:
            policy["delivery_workers"] = delivery_workers
        if max_assembly_instances != 128:
            policy["max_assembly_instances"] = max_assembly_instances
        if binding is not None:
            policy["require_use_policy"] = True
        if shared_fetch_root is not None:
            policy["shared_fetch_root"] = str(Path(shared_fetch_root).resolve())
        if require_independent_first:
            policy["require_independent_first"] = True
        if network_revision_limit is not None:
            policy["network_revision_limit"] = network_revision_limit
        if log_worker_metadata:
            policy["log_worker_metadata"] = True
        if policy_path.exists():
            previous = read_json(policy_path)
            started = previous["started_utc"]
            if cache_before is None:
                policy["cache_before"] = previous["options"]["cache_before"]
            if previous["options"] != policy:
                raise ValueError("online policy changed; resume with the recorded policy or start a new Run")
        else:
            started = now()
            if cache_before is None:
                policy["cache_before"] = time.time()
            launch = dict(started_utc=started, options=policy)
            if binding is not None:
                launch["use_decisions"] = binding
            durable_json(policy_path, launch)
        if resume:
            pause_path.unlink(missing_ok=True)
    queues = deque()
    start = now()
    clock = time.monotonic()
    deferred = {}
    for sample in samples:
        sid = sample["case"]["id"]
        candidates = sorted(query(root, sid)["entities"].items())
        if candidates:
            queues.append((sid, deque(candidates)))
            if online and defer_ineligible_holo:
                try:
                    _, holo, _ = prepare(root, sid)
                except (OSError, RuntimeError, ValueError, KeyError, IndexError):
                    # A failed precheck cannot prove scope exclusion. Let the
                    # normal per-relation screen record the preparation error.
                    continue
                blockers = science.coordinate_target_blockers(holo)
                if blockers:
                    deferred[sid] = blockers
    jobs = []
    while queues:
        sid, remaining = queues.popleft()
        pdb, entities = remaining.popleft()
        job = (root, sid, pdb, entities, sources[pdb], meta[pdb], prefilter)
        jobs.append(job if max_assembly_instances == 128 else (*job, max_assembly_instances))
        if remaining:
            queues.append((sid, remaining))
    if online:
        def checkpoint(state):
            durable_json(status_path, dict(state=state, started_utc=started, updated_utc=now(),
                                         sites=len(samples), candidate_relations=len(jobs)))

        checkpoint("running")
        from apo_c_site_fetch import screen_as_ready
        try:
            completed = screen_as_ready(root, jobs, workers, fetch_workers, max_attempts, deadline, cache_runs,
                                        policy["cache_before"], catalog=read_json(root / "run.json")["catalog"],
                                        pause=pause_path.exists, priority=priority, started_utc=started, rounds=rounds,
                                        async_delivery=async_delivery, release_retry_slot=release_retry_slot,
                                        deferred_sites=deferred,
                                        shared_fetch_root=Path(policy["shared_fetch_root"]) if shared_fetch_root else None,
                                        require_independent_first=require_independent_first,
                                        network_revision_limit=network_revision_limit,
                                        log_worker_metadata=log_worker_metadata,
                                        delivery_workers=delivery_workers)
        except Exception:
            checkpoint("interrupted")
            raise
        if not completed:
            checkpoint("paused")
            print("PAUSED", root, flush=True)
            return
    else:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            for i, row in enumerate(pool.map(screen, jobs, chunksize=1), 1):
                if i % 25 == 0:
                    print(i, "/", len(jobs), row, flush=True)
    finish = now()
    screen_seconds = time.monotonic() - clock
    t = time.monotonic()
    result = rank_sites(root, samples, counts, online, require_independent_first=require_independent_first)
    ru = resource.getrusage(resource.RUSAGE_CHILDREN)
    durable_json(
        root / "screen_cost.json",
        {
            "start": start,
            "screen_finished": finish,
            "screen_s": screen_seconds,
            "ranking_s": time.monotonic() - t,
            "workers": workers,
            "worker_cpu_s": ru.ru_utime + ru.ru_stime,
            "largest_worker_peak_rss_kib": ru.ru_maxrss,
            "candidate_relations": len(jobs),
        },
    )
    if online:
        pending_delivery = next(root.glob('by_site/*/deliveries/*.technical.json'), None)
        source_cost = read_json(root / "source_delivery_cost.json")
        state = ("source_pending" if source_cost["source_validation_failures"]
                 else "delivery_pending" if pending_delivery else "screened")
        checkpoint(state)
    print("RANKED", {h: len(rows) for h, rows in result.items()}, flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    parser.add_argument("--workers", type=int, default=12)
    parser.add_argument("--complete-sites", action="store_true",
                        help="screen registered whole-target and required-chain observations")
    parser.add_argument("--complete-discovery", action="store_true",
                        help="search all required receptor chains from registered Holo-only inputs")
    parser.add_argument("--prefilter-domain", action="store_true")
    parser.add_argument("--resolve-sealed-originals", action="store_true",
                        help="resolve exact originals from the sealed catalog and explicit approved cache, without downloading")
    parser.add_argument("--fetch-missing", action="store_true", help="fetch missing frozen revisions and deliver ready pairs")
    parser.add_argument("--shared-fetch-root", type=Path,
                        help="share an explicit cohort's frozen-revision claims and common coordinate lanes")
    parser.add_argument("--network-revision-limit", type=int,
                        help="total distinct revisions reserved for this ordinary Run across invocations")
    parser.add_argument("--require-independent-first", action="store_true",
                        help="rank and count only exact current independently approved observations")
    parser.add_argument("--fetch-workers", type=int, default=2)
    parser.add_argument("--max-fetch-attempts", type=int, default=2, help="total per pinned file across resumes")
    parser.add_argument("--fetch-deadline", type=float, default=30)
    parser.add_argument("--apo-cache-runs", type=Path, help="sibling Apo run collection (default: parent of this run)")
    parser.add_argument("--apo-cache-before", type=float, help="latest receipt mtime (Unix seconds), for historical cost replay")
    parser.add_argument("--fetch-order", default="priority", choices=("priority", "fixed", "rounds"),
                        help="priority to sites without a verified first pair, or fixed wave order")
    parser.add_argument("--async-delivery", action="store_true", help="use one independent bounded export and readback worker")
    parser.add_argument("--release-retry-slot", action="store_true", help="let another file use the HTTP worker during retry backoff")
    parser.add_argument("--defer-ineligible-holo", action="store_true",
                        help="defer candidates serving only Holo targets outside the coordinate site's ligand scope")
    parser.add_argument("--max-assembly-instances", type=int, default=128,
                        help="expansion budget for a separately scoped supplement run")
    parser.add_argument("--require-use-policy", action="store_true",
                        help="require a version and SHA-256 registered in run.json")
    parser.add_argument("--complete-candidate-limit", type=int, default=256)
    parser.add_argument("--complete-supplement-candidates",type=int,default=0,
                        help="on resume, add one bounded exact-sequence pass for fully screened zero-first sites")
    parser.add_argument("--complete-candidate-seconds", type=int, default=180,
                        help="cooperative time budget for each complete-site measurement or delivery")
    parser.add_argument("--complete-network-revisions", type=int, default=128)
    parser.add_argument("--complete-wall-seconds", type=int, default=14400)
    control = parser.add_mutually_exclusive_group()
    control.add_argument("--pause", action="store_true", help="stop dispatching and finish active work")
    control.add_argument("--status", action="store_true", help="show progress from persisted receipts")
    control.add_argument("--resume", action="store_true", help="continue using the Run's recorded online policy")
    args = parser.parse_args()
    if min(args.workers, args.fetch_workers, args.fetch_deadline, args.max_assembly_instances) <= 0 or args.max_fetch_attempts < 0:
        parser.error("worker counts and deadlines must be positive; attempts may be zero for a cache-only run")
    if args.resolve_sealed_originals and (args.fetch_missing or args.resume):
        parser.error("--resolve-sealed-originals is a separate offline, zero-download mode")
    if args.network_revision_limit is not None and args.network_revision_limit < 0:
        parser.error("ordinary revision allowance cannot be negative")
    if args.shared_fetch_root and (not args.fetch_missing or args.complete_discovery or args.resume):
        parser.error("shared fetching requires a new online screening Run")
    if (args.require_independent_first or args.network_revision_limit is not None) and (
            not args.fetch_missing or args.complete_sites or args.complete_discovery or args.resume):
        parser.error("independent first view and ordinary revision budget require a new ordinary online Run")
    root = args.run.resolve()
    if args.complete_discovery:
        from apo_c_complete_site import discover_complete
        from concurrent.futures import ThreadPoolExecutor
        ids=read_json(root/"complete_holo_inputs.json")
        def discover(sid):
            try:
                return sid,discover_complete(root,sid)
            except (OSError, RuntimeError, ValueError, KeyError) as error:
                return sid,{"status":"TECHNICAL_QUERY_FAILURE","entities":{},"reason":str(error)}
        with writer_lock(root/".site-writer.lock"), ThreadPoolExecutor(max_workers=min(4,args.workers)) as pool:
            output=root/"complete_discovery.json"
            if output.exists():
                raise ValueError("complete-site discovery already frozen")
            durable_json(output,dict(pool.map(discover,ids)))
        return
    policy_path = root / "online_policy.json"
    status_path = root / "online_status.json"
    pause_path = root / "pause.request.json"
    if args.pause or args.status:
        gap = root / "use_policy.technical.json"
        if args.status and gap.is_file():
            print(json.dumps(read_json(gap)))
            return
        if not policy_path.is_file():
            parser.error("no online Run policy found")
        if args.pause:
            durable_json(pause_path, dict(requested_utc=now()))
        progress = read_json(status_path) if status_path.is_file() else {}
        status = progress.get("state", "ready")
        if status == "running" and pause_path.is_file():
            status = "pause_requested"
        if progress.get("state") == "running":
            import fcntl
            with (root / ".site-writer.lock").open("rb") as lock:
                try:
                    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
                except BlockingIOError:
                    pass
                else:
                    status = "paused" if pause_path.exists() else "interrupted"
        print(json.dumps(dict(state=status, last_checkpoint=progress.get("updated_utc"),
                              candidate_relations=progress.get("candidate_relations"),
                              screened=sum(1 for _ in root.glob("by_site/*/screen/*/screen.json")),
                              verified=sum(1 for _ in root.glob("by_site/*/deliveries/*.verified.json")),
                              rejected=sum(1 for _ in root.glob("by_site/*/deliveries/*.rejected.json")),
                              delivery_pending=sum(1 for _ in root.glob('by_site/*/deliveries/*.technical.json')),
                              network_attempts=sum(1 for _ in root.glob("pinned_fetch/*/attempt-*/started.json")))))
        return
    registered = read_json(policy_path).get("options", {}) if policy_path.is_file() else {}
    complete = args.complete_sites or (args.resume and registered.get("complete"))
    with writer_lock(root / ".site-writer.lock"):
        try:
            if complete:
                online = args.fetch_missing or registered.get("complete")
                if online:
                    from apo_c_complete_online import complete_online
                    if (args.resolve_sealed_originals or args.fetch_order!="priority"
                            or args.fetch_workers>4 or args.max_fetch_attempts>2 or args.fetch_deadline>90
                            or min(args.complete_candidate_limit,args.complete_wall_seconds,args.complete_candidate_seconds) < 1
                            or args.workers > 32
                            or min(args.complete_network_revisions,args.complete_supplement_candidates)<0):
                        parser.error("complete-site online mode requires fixed priority, at most four lanes and two 90-second attempts")
                    settings=dict(workers=args.workers,fetch_workers=args.fetch_workers,fetch_attempts=args.max_fetch_attempts,
                        fetch_deadline=args.fetch_deadline,cache_runs=str(args.apo_cache_runs.resolve()) if args.apo_cache_runs else None,
                        network_revision_limit=args.complete_network_revisions,candidate_limit=args.complete_candidate_limit,
                        wall_seconds=args.complete_wall_seconds,cache_before=args.apo_cache_before,
                        candidate_seconds=args.complete_candidate_seconds,
                        supplement_candidate_limit=args.complete_supplement_candidates)
                    if args.shared_fetch_root is not None:
                        settings['shared_fetch_root'] = str(args.shared_fetch_root.resolve())
                    if args.async_delivery:
                        settings['async_delivery'] = True
                    if args.release_retry_slot:
                        settings['release_retry_slot'] = True
                    complete_online(root,settings,resume=args.resume)
                else:
                    if args.resolve_sealed_originals:
                        parser.error("offline complete measurements require pinned source inputs")
                    from apo_c_complete_site import execute_complete
                    execute_complete(root,args.workers)
                return
            if args.resume:
                if not policy_path.is_file():
                    parser.error("no online Run policy found")
                options = read_json(policy_path)["options"]
                if options["cache_runs"]:
                    options["cache_runs"] = Path(options["cache_runs"])
                if args.require_use_policy:
                    options["require_use_policy"] = True
                run_screen(root, online=True, resume=True, **options)
            else:
                run_screen(root, args.workers, args.prefilter_domain, args.fetch_missing, args.fetch_workers,
                           args.max_fetch_attempts, args.fetch_deadline, args.apo_cache_runs, args.apo_cache_before,
                           args.fetch_order != "fixed", rounds=args.fetch_order == "rounds",
                           async_delivery=args.async_delivery, release_retry_slot=args.release_retry_slot,
                           defer_ineligible_holo=args.defer_ineligible_holo,
                           max_assembly_instances=args.max_assembly_instances, require_use_policy=args.require_use_policy,
                           resolve_sealed_originals=args.resolve_sealed_originals,
                           shared_fetch_root=args.shared_fetch_root,
                           require_independent_first=args.require_independent_first,
                           network_revision_limit=args.network_revision_limit)
        except UsePolicyError as error:
            gap = dict(error.as_receipt(), updated_utc=now())
            durable_json(root / "use_policy.technical.json", gap)
            parser.exit(2, json.dumps(gap) + "\n")


if __name__ == "__main__":
    main()
