"""Build a compact, non-authoritative outcome ledger from immutable Apo window receipts."""
import argparse
from collections import Counter, defaultdict
from datetime import datetime, timezone
import gzip
import json
import os
from pathlib import Path
import tempfile

from apo_batch_release import withheld_stage
from apo_c_pilot import read_json, sha
from apo_c_site_run import writer_lock
from apo_c_use_decisions import current_consumer
from holo_archive_runtime import durable_json, sync_path


def site_record(outcome, base, qualified, policy, reviewed, flagged):
    sid = outcome["system_id"]
    if base["system_id"] != sid or qualified["system_id"] != sid:
        raise ValueError("site identity mismatch")
    first = qualified["first"]
    if first and not base["first"]:
        raise ValueError("independent review introduced a new pairing")
    stage = outcome["state"]
    if not first and qualified.get("withheld"):
        stage = withheld_stage(qualified, reviewed)
    role = outcome.get("holo_ligand_role")
    reasons = sorted({v["reason"] for v in qualified.get("withheld", [])})
    result = dict(system_id=sid, state=stage, original_state=outcome["state"],
                  reviewed_independently=sid in reviewed, withheld_reasons=reasons,
                  holo_role=role, structural_first=bool(first),
                  role_confirmed_first=bool(first and role == "PASS"),
                  direct_unbound_first=False, technical_relations=outcome.get("technical_relations", 0),
                  continuation=outcome.get("continuation", []), scope_reasons=outcome.get("scope_reasons", []))
    issues = (outcome.get("holo_scope_evidence") or {}).get("issues", [])
    for key in ("followup_candidates", "unlocatable_copies"):
        if key in outcome:
            result[key] = outcome[key]
    missing = [x.get("detail") for x in issues if x["reason"] == "TARGET_MEMBER_HEAVY_ATOMS_UNRESOLVED"]
    if missing and all(isinstance(x, list) and len(x) == 2 and x[1] == ["OXT"] for x in missing):
        result["terminal_only_recorded_gap"] = set(result["scope_reasons"]) == {"TARGET_MEMBER_HEAVY_ATOMS_UNRESOLVED"}
    if not first:
        result["followup"] = followup(result)
        return result
    observation = first["eligible_instances"][0]
    path = Path(first["receipt"])
    raw = read_json(path)
    pair_sha = sha(path)
    if (raw["system_id"], raw["pdb"]) != (sid, first["pdb"]):
        raise ValueError("selected first differs from pair receipt")
    approved = policy.independently_reviewed_receipt(raw, pair_sha)
    record, = [row for row in approved["records"] if row["apo_observation"] == observation]
    if record.get("holo_ligand_role") != role:
        raise ValueError("role differs between pair and window")
    special = (sid, first["pdb"], json.dumps(observation, sort_keys=True)) in flagged
    result.update(pdb=first["pdb"], copy=observation, pair_sha256=pair_sha,
                  direct_unbound_first=record["direct_unbound_use"]["status"] == "ELIGIBLE",
                  further_review=special)
    result["role_and_direct_first"] = result["role_confirmed_first"] and result["direct_unbound_first"] and not special
    return result


def followup(row):
    """Separate actionable gaps from qualified claims and exclusions in older ledgers."""
    work = set(row["continuation"])
    if work & {"query_retry_pending", "source_or_readback", "revision_metadata", "query_retry_exhausted", "metadata_timeout"}:
        return "technical"
    if work & {"assembly_capacity", "source_capacity"}:
        return "resource_review"
    if "residue_ambiguity" in work:
        return "residue_review"
    if "projection_unlocatable" in work:
        return "projection_review"
    if "HOLO_ADDITIONAL_POLYMER_SCOPE" in row["withheld_reasons"]:
        return "interface_review"
    if work & {"assignment_budget", "candidate_time_budget"}:
        return "slow_relation"
    if "candidate_budget" in work:
        return "remaining_candidates"
    if row["state"] == "BASE_POLICY_EXCLUDED":
        return "excluded_known_copies"
    if row["state"] == "INDEPENDENT_HOLD":
        return "independent_review"
    if row.get("terminal_only_recorded_gap"):
        return "terminal_evidence_review"
    if row["state"] in {"ZERO_CANDIDATES", "ZERO_JOINT_CANDIDATES"}:
        return "recheck_on_new_snapshot"
    return "scope_or_evidence_review"


def build_window(run, name, receipt, flagged):
    root = run / "actual" / name
    pointer = root / "current_consumption.json"
    if sha(pointer) != receipt["pointer_sha256"]:
        raise ValueError(f"consumption pointer changed: {name}")
    view, policy = current_consumer(root)
    review = root / "mixed_independent_review.json"
    if sha(review) != read_json(pointer)["review_sha256"]:
        raise ValueError(f"independent review changed: {name}")
    reviewed = {x["system_id"] for x in read_json(review)["records"]}
    base = {x["system_id"]: x for x in read_json(root / "dispatch_consumer_index.json")["sites"]}
    sites = {x["system_id"]: x for x in read_json(view / "qualified_index.json")["sites"]}
    outcomes = read_json(view / "site_outcomes.json")
    if set(sites) != set(base) or len(sites) != len(outcomes) or len(sites) != receipt["sites"]:
        raise ValueError(f"window denominator changed: {name}")
    result = [site_record(o, base[o["system_id"]], sites[o["system_id"]], policy, reviewed, flagged)
              for o in outcomes]
    if (len({x["system_id"] for x in result}) != len(sites)
            or sum(x["structural_first"] for x in result) != receipt["firsts"]
            or sha(pointer) != receipt["pointer_sha256"]):
        raise ValueError(f"window changed during outcome reconciliation: {name}")
    return result


def run_report(run, destination):
    manifest = read_json(run / "windows.json")
    flagged = set()
    for path in (run / "qualification").glob("*.json"):
        for x in read_json(path).get("excluded_from_strict_subset", []):
            flagged.add((x["system_id"], x["candidate"], json.dumps(x["copy"], sort_keys=True)))
    groups = defaultdict(Counter)
    seen = set()
    stages, tasks, fingerprints = Counter(), Counter(), {}
    pointers = {}
    with tempfile.NamedTemporaryFile(dir=destination, delete=False) as file:
        temp = Path(file.name)
    try:
        with gzip.open(temp, "wt", encoding="utf-8", compresslevel=3) as stream:
            for path in sorted((run / "window_receipts").glob("part_*.json")):
                receipt = read_json(path)
                if receipt["state"] != "SEALED":
                    continue
                name = path.stem
                group = manifest[name]["group"]
                fingerprints[name] = sha(path)
                pointers[name] = receipt["pointer_sha256"]
                for record in build_window(run, name, receipt, flagged):
                    if record["system_id"] in seen:
                        raise ValueError("duplicate System across sealed windows")
                    seen.add(record["system_id"])
                    stages[record["state"]] += 1
                    if not record["structural_first"]:
                        tasks[record["followup"]] += 1
                    groups[group].update({key: int(record.get(key, False)) for key in
                                          ("structural_first", "role_confirmed_first", "direct_unbound_first",
                                           "role_and_direct_first", "further_review", "terminal_only_recorded_gap")})
                    groups[group]["sites"] += 1
                    record.update(window=name, group=group)
                    stream.write(json.dumps(record, sort_keys=True, separators=(",", ":")) + "\n")
        with temp.open("rb") as stream:
            os.fsync(stream.fileno())
        signature = sha(temp)
        target = destination / (signature + ".jsonl.gz")
        os.replace(temp, target)
        if os.name == "posix":
            sync_path(destination)
        if any(sha(run / "window_receipts" / (n + ".json")) != h
               or sha(run / "actual" / n / "current_consumption.json") != pointers[n]
               for n, h in fingerprints.items()):
            raise ValueError("input window changed during audit")
        summary = dict(updated_utc=datetime.now(timezone.utc).isoformat(), windows=len(fingerprints),
                       sites=len(seen), groups=groups, stages=stages, zero_followup=tasks,
                       ledger=target.name, sha256=signature, receipt_sha256=fingerprints,
                       pointer_sha256=pointers, freeze_sha256=sha(run / "roster/freeze.json"))
        durable_json(destination / "summary.json", summary)
        print(json.dumps({k: v for k, v in summary.items() if k != "receipt_sha256"}, sort_keys=True))
    finally:
        temp.unlink(missing_ok=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()
    args.destination.mkdir(parents=True, exist_ok=True)
    with writer_lock(args.destination / ".writer.lock"):
        run_report(args.run, args.destination)


if __name__ == "__main__":
    main()
