"""Review sealed complete-site Apo deliveries for the common batch release."""
import argparse
import ast
from collections import Counter, defaultdict
from functools import lru_cache
import hashlib
import json
import multiprocessing as mp
import os
from pathlib import Path
import re
import time
from types import FunctionType, ModuleType

import numpy as np
from scipy.spatial import cKDTree

from apo_batch_release import require, sealed
from apo_c_complete_site import SCOPE
from apo_c_complex_pilot import COMPOSITE_SOURCE_EXACT
from apo_c_discovery_routes import composite_source_taxa
from apo_c_pilot import read_json, sha
from apo_c_site_run import site_path
from apo_c_use_decisions import current_decisions, readback_pending
from holo_archive_runtime import durable_json


MEASUREMENT_ERRORS = (OSError, ValueError, KeyError, IndexError, TypeError,
                      ArithmeticError, RuntimeError, AssertionError)

# Only these reviewed versions are compatible. The original batch scripts
# have module-level enrollment code, so load their scientific functions only.
SCORER_FILES = {
    "full1471_20261203_v1/score_released_batch1471.py":
        "6d0ac5cf40014b05a5805fd158f0c6a934958967eeaaedf82715d4cbf5c67a98",
    "full1471_20261203_v1/fixed_revision_scope_patch.py":
        "e16ac856e9fe324015198c8257f0b5269a5e0bb1da129397e0c6695da249d398",
    "training_fixed_review_v2.py":
        "a0bc6b5d67185e6cb545910d8bcc6fa93e8dc89e237cbba8c7011a318fc56710",
    "diagnostic152_complex52_20261203_v1/score_online12_migration.py":
        "0a7f038e6f6b13b72380043d4ef26db1bf28fa947763e61fbe56f363630a2de4",
    "diagnostic152_complex52_20261203_v1/score_complex52_v1.py":
        "70836d49c635e17621f8ea1ffae66d903cddc035b5774adae763ae397321c7c5",
    "diagnostic152_complex52_20261203_v1/certify_complex52_inputs.py":
        "9ae53664d23c6a1656453f8dcdc73fad7218e1c35e496b549b9d1c94437715e0",
    "diagnostic152_complex52_20261203_v1/score_complex_followup812.py":
        "7f9eefa5fc16bf0a7fb7ec563ad17ab2671b1033e7db8ffa0ce57db8ae6bb81e",
}


def bound_source(path, expected):
    text = path.read_bytes()
    require(hashlib.sha256(text).hexdigest() == expected,
            f"complex scorer source fingerprint differs: {path.name}")
    return text


def definitions(source, path, names):
    functions = {node.name: node for node in ast.parse(source, filename=path).body
                 if isinstance(node, ast.FunctionDef) and node.name in names}
    require(functions.keys() == set(names), f"complex scorer function is missing: {path}")
    return functions


def load_definitions(sources, path, names, namespace):
    nodes = definitions(sources[path], path, names)
    exec(compile(ast.Module(body=list(nodes.values()), type_ignores=[]), path, "exec"), namespace)
    return namespace


def legacy_qualification(sources, path, namespace):
    """Apply the existing reviewer's literal qualification edits to its function."""
    legacy = "diagnostic152_complex52_20261203_v1/score_complex52_v1.py"
    boot = definitions(sources[legacy], legacy, {"boot_scope"})["boot_scope"]
    cert = sources[path].decode()
    fn = definitions(cert, path, {"qualification"})["qualification"]
    code = ast.get_source_segment(cert, fn)
    for line in boot.body:
        value = line.value if isinstance(line, ast.Assign) else None
        if (isinstance(value, ast.Call) and isinstance(value.func, ast.Attribute)
                and value.func.attr == "replace"):
            before, after = (ast.literal_eval(arg) for arg in value.args)
            require(code.count(before) == 1, "complex qualification patch anchor changed")
            code = code.replace(before, after)
    exec(compile(code, path, "exec"), namespace)


def assembly_neighbors(coordinates):
    """Cache one live assembly per reviewer, keeping the scorer's traversal order."""
    current = None
    rows = []
    owner = []
    tree = None

    def nearby(assembly, probes):
        nonlocal current, rows, owner, tree
        if current is not assembly:
            points = []
            new_rows = []
            new_owner = []
            for instance, (op, residues) in assembly.items():
                for auth, residue in residues:
                    if residue.is_water():
                        continue
                    atoms = coordinates(op, residue)
                    if atoms:
                        points.extend(atom[1] for atom in atoms)
                        new_owner.extend([len(new_rows)] * len(atoms))
                        new_rows.append((instance, op, auth, residue))
            if not points or not np.isfinite(points).all():
                return assembly.items()
            tree = cKDTree(np.asarray(points))
            current, rows, owner = assembly, new_rows, new_owner
        # The original loop still computes exact distances and applies its 2.5 A cutoff.
        indices = tree.query_ball_point(probes, 2.500001)
        selected = sorted({owner[i] for group in indices for i in group})
        hits = {}
        for pos in selected:
            instance, op, auth, residue = rows[pos]
            hits.setdefault(instance, (op, []))[1].append((auth, residue))
        return hits.items()

    return nearby


def load_scorer(scorer_path, expected):
    entry = "full1471_20261203_v1/score_released_batch1471.py"
    require(scorer_path.name == Path(entry).name and expected == SCORER_FILES[entry],
            "unsupported complex scorer version")
    root = scorer_path.parent.parent
    sources = {key: bound_source(scorer_path if key == entry else root / key, fingerprint)
               for key, fingerprint in SCORER_FILES.items()}
    engine = ModuleType("aphcp_complex_review_structure")
    structure = "training_fixed_review_v2.py"
    exec(compile(sources[structure], structure, "exec"), vars(engine))
    # The archived helper uses hashlib.file_digest, which was added in Python
    # 3.11. Reuse the equivalent project SHA reader on the project runtime.
    engine.sha = lambda path: sha(Path(path))
    load_definitions(sources, "full1471_20261203_v1/fixed_revision_scope_patch.py",
                     {"install"}, {})["install"](engine)
    namespace = vars(engine).copy()
    namespace.update(Counter=Counter, defaultdict=defaultdict, lru_cache=lru_cache, re=re)
    package = "diagnostic152_complex52_20261203_v1/"
    cert = package + "certify_complex52_inputs.py"
    load_definitions(sources, cert, {"soft", "topo", "gid"}, namespace)
    legacy_qualification(sources, cert, namespace)
    load_definitions(sources, package + "score_complex52_v1.py", {"inverse"}, namespace)
    online = package + "score_online12_migration.py"
    load_definitions(sources, online, {"pair_tax", "rawpoly", "scope_topology", "eval_receipt"}, namespace)
    namespace["_original_pair_tax"] = namespace["pair_tax"]
    load_definitions(sources, entry, {"_fixed_taxonomic_lineage"}, namespace)
    namespace["pair_tax"] = namespace["_fixed_taxonomic_lineage"]
    followup = package + "score_complex_followup812.py"
    load_definitions(sources, followup, {"asset_index", "assent", "checked"}, namespace)
    risk = definitions(sources[followup], followup, {"risk_and_fit"})["risk_and_fit"]
    # Its function-local import would bypass the fingerprinted, patched module.
    risk.body = [line for line in risk.body if not isinstance(line, ast.ImportFrom)]
    if os.getenv("APO_REVIEW_SPATIAL_INDEX", "0") == "1":
        loops = [node for node in ast.walk(risk)
                 if isinstance(node, ast.For) and ast.unparse(node.iter) == "au.items()"]
        require(len(loops) == 1, "review assembly loop differs")
        namespace["_assembly_neighbors"] = assembly_neighbors(namespace["res_coords"])
        query = ast.parse("_assembly_neighbors(au, xyz)", mode="eval").body
        loops[0].iter = ast.copy_location(query, loops[0].iter)
        ast.fix_missing_locations(risk)
    exec(compile(ast.Module(body=[risk], type_ignores=[]), followup, "exec"), namespace)
    namespace["qual"] = namespace["qualification"]
    return namespace


def holo_context(sample, science):
    identity = sample["identity"]
    key = (sample["source_uri"], identity["source_sha256"], identity["revision"], identity["pdb_id"])
    fixed = science["original"](*key)
    models = identity["model_scope"]
    require(len(models) == 1 and len(fixed[1]) == 1 and fixed[1][0].num == models[0],
            "Holo model differs from the frozen complete scope")
    require(fixed[2] == {"X-RAY DIFFRACTION"}, "Holo method lacks complete-use validation")
    units = science["units"](*key, str(identity["assembly"]), models[0])
    atoms, members, _, _ = science["targets_from"](identity, units)
    required = [entry[0] for entry in identity["binding_instances"]]
    require(required and len(required) == len(set(required)), "ambiguous required Holo receptor")
    contacts = {}
    tree = cKDTree(np.asarray([atom[1] for atom in atoms]))
    target_copies = {member[0] for member in members}
    for copy, (operator, residues) in units.items():
        if copy in target_copies:
            continue
        observed = set()
        for _, residue in residues:
            if residue.label_seq is None or residue.entity_id not in fixed[3]:
                continue
            xyz = [atom[1] for atom in science["res_coords"](operator, residue)]
            if xyz and min(tree.query(xyz)[0]) <= 4:
                observed.add(residue.label_seq)
        if observed:
            contacts[copy] = sorted(observed)
    links, external, issues = science["topo"](identity, fixed, units, members)
    if set(required) != contacts.keys():
        issues.append("required_holo_receptor_contact_scope_differs")
    if external:
        issues.append("external_target_connection_requires_independent_scope")
    # Use the same fixed-source crystal survey as the ordinary independent
    # scorer. A polymeric target is part of the target, not an extra receptor.
    selected = set(required) | target_copies
    neighbors = []
    if science["crystal"](*key, models[0]) is None:
        issues.append("holo_crystal_scope_unmeasured")
    else:
        ignored = [(copy.split(".", 1)[1], units[copy][0]) for copy in sorted(selected)]
        neighbors = [row for row in science["gather_extra_crystal"](
            key, models[0], tree.data, ignored) if row["key"][-1] == "Polymer"]
        if neighbors:
            issues.append("additional_holo_crystal_scope_unresolved")
    subject = {"identity": identity, "proof": {"holo_required_copies": required},
               "holo_crystal_neighbors": neighbors}
    card = {"within_target_connections": links}
    return subject, (None, card, None, (key, fixed, units, atoms, contacts)), issues


def composite_identity_evaluator(record, reconstructed, apo, science):
    """Independently read exact matched monomers and full declared source sets."""
    evaluate = science["eval_receipt"]
    claims = [claim for claim in record.get("fallback_chain_identity_proof", ())
              if claim["identity_evidence"] == COMPOSITE_SOURCE_EXACT]
    if not claims:
        return evaluate
    _, holo, holo_units, _, _ = reconstructed[3]
    obs = record["apo_observation"]
    source = record["apo_original"]
    apo_units = science["units"](source["path"], source["sha256"], source["revision"],
                                 record["candidate"], str(obs["assembly"]), obs["model"])
    assignment = dict(obs["required_chain_assignment"])
    approved = {}
    used = set()
    for v in claims:
        h, c = v["holo_copy"], v["candidate_copy"]
        if h in used or assignment.get(h) != c:
            return None
        used.add(h)
        entities = []
        for raw, units, key in ((holo, holo_units, h), (apo, apo_units, c)):
            actual = {str(residue.entity_id) for _, residue in units[key][1]
                      if residue.label_seq is not None and residue.entity_id in raw[3]}
            if len(actual) != 1:
                return None
            entities.append(actual.pop())
        left, right = entities
        if (left, right) != (v["holo_entity"], v["candidate_entity"]):
            return None
        htax, ctax = composite_source_taxa(holo[0], left), composite_source_taxa(apo[0], right)
        if not htax or htax != ctax or list(htax) != v.get("source_taxa"):
            return None
        hpoly, cpoly = science["rawpoly"](holo, left), science["rawpoly"](apo, right)
        if len(hpoly) < 40 or hpoly != cpoly or any(len(value) != 1 for value in hpoly.values()):
            return None
        if holo[4].get(left, set()) != apo[4].get(right, set()):
            return None
        approved[(id(holo[0]), left)] = htax
        approved[(id(apo[0]), right)] = ctax

    def exact_composite_taxon(raw, entity):
        accession, taxon = science["pair_tax"](raw, entity)
        return accession, set(approved.get((id(raw[0]), str(entity)), taxon))

    # Use the same guarded scientific evaluator with the independently bound
    # species sets only for these actual entities inside this one evaluation.
    return FunctionType(evaluate.__code__, dict(evaluate.__globals__, pair_tax=exact_composite_taxon))


def assess_copy(record, raw, science, context):
    if record.get("scope") != SCOPE or not record.get("complete_target_scope", {}).get("complete"):
        return {"status": "hold_independent_review", "reason": "complete_target_scope_not_supported"}
    observation = record["apo_observation"]
    assignment = observation["required_chain_assignment"]
    subject, reconstructed, issues = context
    receptors = set(subject["proof"]["holo_required_copies"])
    require(len(assignment) == len(receptors)
            and {a for a, _ in assignment} == receptors
            and len({b for _, b in assignment}) == len(receptors)
            and observation["instance"] in {b for _, b in assignment},
            "invalid complete receptor assignment")
    original = record["apo_original"]
    apo = science["original"](original["path"], original["sha256"], original["revision"], record["candidate"])
    if apo[2] != {"X-RAY DIFFRACTION"} or len(apo[1]) != 1:
        return {"status": "hold_independent_review", "reason": "candidate_method_or_model_requires_specialized_review"}
    evaluate = composite_identity_evaluator(record, reconstructed, apo, science)
    if evaluate is None:
        return {"status": "hold_independent_review", "reason": "composite_source_identity_not_reproduced"}
    verdict = evaluate(subject, reconstructed, record, record, raw)
    status = verdict["status"]
    if status == "confirmed_occupied":
        return dict(verdict, status="wrong_competitive_occupancy", scorer_status=status)
    if issues:
        return dict(verdict, status="hold_independent_review", scorer_status=status,
                    flags=sorted(set([*verdict.get("flags", ()), *issues])),
                    **({"holo_crystal_neighbors": subject["holo_crystal_neighbors"]}
                       if subject.get("holo_crystal_neighbors") else {}))
    if status == "supported":
        return dict(verdict, status="credible_structural_empty_site", scorer_status=status)
    if status == "hold_independent_review":
        return verdict
    return dict(verdict, status="unresolved_independent_measurement", scorer_status=status,
                reason="unrecognized complex scientific verdict")


_PARALLEL_REVIEW_MEASURE = None


def _parallel_review_task(job):
    from apo_c_worker_budget import cpu_lease

    with cpu_lease():
        return _PARALLEL_REVIEW_MEASURE(job)


def selector_fields(row):
    return {key: row[key] for key in ("system_id","candidate","copy","pair_sha256")}


def review_complex(run, scorer_path, scorer_sha256, destination):
    """Independently measure every eligible observation in a sealed complex dispatch."""
    run, scorer_path, destination = Path(run).resolve(), Path(scorer_path).resolve(), Path(destination)
    started = time.monotonic()
    closeout = run / "dispatch_closeout.json"
    dispatch_sha = sha(closeout)
    samples, sites = sealed(run)
    policy = current_decisions(run, required=True)
    science = load_scorer(scorer_path, scorer_sha256)
    records, inventory, pair_counts = [], Counter(), Counter()
    selectors = set()
    active_sid, context = None, None
    # The dispatch seal must bind the exact eligible inventory used for review
    # and release. Verify its generic, pathway-independent form as well.
    require("dispatch_consumer_index.json" in read_json(closeout)["files"],
            "dispatch seal does not bind the complex consumer index")

    @lru_cache(maxsize=1024)
    def fingerprint(path):
        return sha(Path(path))

    jobs = []
    for position,path in enumerate(sorted(run.glob("by_site/*/deliveries/*.verified.json"))):
        raw = read_json(path)
        if readback_pending(path, raw):
            continue
        sid, candidate = raw["system_id"], raw["pdb"]
        require(sid in samples and re.fullmatch(r"[A-Z0-9]{4}", candidate)
                and path == site_path(run, sid) / "deliveries" / (candidate + ".verified.json"),
                "complete receipt does not belong to its frozen Holo relation")
        eligible = policy.receipt(raw)["records"]
        if not eligible:
            continue
        screen = site_path(run, sid) / "screen" / candidate / "screen.json"
        require(fingerprint(screen) == raw["screen_sha256"], "complete screen fingerprint differs")
        sample = samples[sid]
        pair_counts[sid] += 1
        digest = fingerprint(path)
        size = sum(Path(asset).stat().st_size for asset in
                   {rec["apo_assembly"]["path"] for rec in eligible if rec.get("apo_assembly")})
        count = len(eligible)
        chunk = count
        if count >= 12:
            chunk = 2 if size >= 8 * 1024 * 1024 else 6
        for lower in range(0,count,chunk):
            upper=min(lower+chunk,count)
            weight=(upper-lower)*(1+size/150000)
            jobs.append((position,lower,upper,path,digest,sid,candidate,weight))

    def measure(job):
        nonlocal active_sid, context
        position,lower,upper,path,digest,sid,candidate,_ = job
        require(fingerprint(path)==digest and sha(path)==digest,"complete receipt changed after dispatch")
        raw=read_json(path)
        eligible=policy.receipt(raw)["records"]
        sample=samples[sid]
        if sid != active_sid:
            active_sid = sid
            for name in ("original", "units", "crystal", "asset_index", "checked"):
                science[name].cache_clear()
            try:
                context = holo_context(sample, science)
            except MEASUREMENT_ERRORS as error:
                context = error
        local_keys, local_records=set(),[]
        for record in eligible[lower:upper]:
            require((record["system_id"], record["candidate"], record["holo_identity"], record["holo_original"])
                    == (sid, candidate, sample["identity"], sample["source_uri"]), "complete record identity mismatch")
            selector = dict(system_id=sid, candidate=candidate, copy=record["apo_observation"], pair_sha256=digest)
            key = json.dumps(selector, sort_keys=True)
            require(key not in local_keys, "duplicate complete independent selector")
            local_keys.add(key)
            try:
                if isinstance(context, Exception):
                    raise context
                original = record["apo_original"]
                assets = raw["file_sha256"]
                require(fingerprint(original["path"]) == assets[original["path"]] == original["sha256"]
                        and fingerprint(sample["source_uri"]) == assets[sample["source_uri"]]
                        == sample["identity"]["source_sha256"], "complete original fingerprint differs")
                for name in ("holo_system", "holo_source_mapping", "holo_assembly", "apo_assembly"):
                    if item := record.get(name):
                        require(fingerprint(item["path"]) == assets[item["path"]], f"complete asset differs: {name}")
                verdict = assess_copy(record, raw, science, context)
                require(isinstance(verdict.get("status"), str) and bool(verdict["status"]),
                        "independent scorer returned no verdict")
                verdict = json.loads(json.dumps(verdict, default=lambda v: v.item(), allow_nan=False))
            except MEASUREMENT_ERRORS as error:
                verdict = dict(status="unresolved_independent_measurement", reason=f"{type(error).__name__}: {error}")
            local_records.append(dict(selector, verdict=verdict))
        require(len(local_records)==upper-lower,"complete review work count differs")
        return position,lower,local_records

    workers=int(os.getenv("APO_COMPLEX_REVIEW_WORKERS","1"))
    require(1<=workers<=32,"invalid complex review process budget")
    if workers>1 and len(jobs)>1:
        global _PARALLEL_REVIEW_MEASURE
        _PARALLEL_REVIEW_MEASURE=measure
        try:
            with mp.get_context("fork").Pool(min(workers,len(jobs))) as pool:
                measured=list(pool.imap_unordered(_parallel_review_task,sorted(jobs,key=lambda task:-task[-1]),chunksize=1))
        finally:
            _PARALLEL_REVIEW_MEASURE=None
    else:
        measured=[measure(job) for job in jobs]
    require(len(measured)==len(jobs),"incomplete parallel review")
    for position,lower,reviewed in sorted(measured):
        for row in reviewed:
            key=json.dumps(selector_fields(row),sort_keys=True)
            require(key not in selectors,"duplicate complete independent selector")
            selectors.add(key)
            inventory[row["system_id"]]+=1
            records.append(row)
    checked_paths=set()
    for _,_,_,path,digest,_,_,_ in jobs:
        if path in checked_paths:
            continue
        require(sha(path)==digest,"complete receipt changed during review")
        checked_paths.add(path)
    require(all((inventory[sid], pair_counts[sid]) == (site["qualified_copies"], site["qualified_pairs"])
                for sid, site in sites.items()), "complete copy inventory differs from the dispatch seal")
    sealed(run)
    require(sha(closeout) == dispatch_sha, "complete dispatch changed during review")
    receipt = dict(schema=1, dispatch_sha256=dispatch_sha, scorer_sha256=scorer_sha256,
                   scorer_dependencies_sha256=SCORER_FILES, records=records)
    if destination.exists():
        require(read_json(destination) == receipt, "choose a new complete independent review output")
    else:
        durable_json(destination, receipt)
    return dict(review_sha256=sha(destination), copies=len(records),
                review_seconds=round(time.monotonic() - started, 2))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    parser.add_argument("scorer", type=Path)
    parser.add_argument("scorer_sha256")
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    print(json.dumps(review_complex(args.run, args.scorer, args.scorer_sha256, args.output), sort_keys=True))


if __name__ == "__main__":
    main()
