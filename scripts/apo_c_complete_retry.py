"""Rerun one budget-deferred complete-site relationship with its fixed local inputs."""
import argparse
import json
from pathlib import Path
import re

from apo_c_complete_discovery import INPUT_FILES
from apo_c_complete_site import (
    candidate_deadline, complete_receipt, measure_one, verify_complete_inputs,
)
from apo_c_pilot import read_json, sha
from apo_c_holo_reference import check_reference_file
from apo_c_site_fetch import publish_pair
from apo_c_site_run import CompleteCandidateTimeout, site_path, writer_lock
from apo_c_use_decisions import live_index
from holo_archive_runtime import durable_json


def retry_candidate(previous, output, system_id, pdb, seconds):
    previous = previous.resolve(strict=True)
    output = output.resolve()
    if (not re.fullmatch(r"[A-Z0-9]{4}", pdb) or not 1 <= seconds <= 7200
            or output.is_relative_to(previous) or previous.is_relative_to(output)):
        raise ValueError("require a candidate ID, a bounded budget and a separate destination")
    cfg = verify_complete_inputs(previous)
    old = site_path(previous, system_id)
    if pdb not in read_json(previous / "complete_pairs.json").get(system_id, ()):
        raise ValueError("relationship was not in the frozen candidate snapshot")
    screen = old / "screen" / pdb / "screen.json"
    delivery = old / "deliveries" / (pdb + ".technical.json")
    note = delivery if delivery.is_file() else screen
    if not note.is_file() or read_json(note).get("reason") != CompleteCandidateTimeout.reason:
        raise ValueError("the relationship has no measured timeout to continue")
    previous_note = sha(note)
    previous_screen = sha(screen)
    if delivery.is_file() and read_json(delivery).get("screen_sha256") != previous_screen:
        raise ValueError("the delivery timeout is stale for the present screening receipt")
    previous_manifest = sha(previous / "complete_inputs.json")
    pin = read_json(previous / "resolved_sources.json").get(pdb)
    original = read_json(previous / "sources.json")[pdb]
    if not pin or not pin.get("source") or pin["revision"] != original["revision"]:
        raise ValueError("the relationship has no resolved original of the frozen revision")
    path, checksum, size, revision = pin["source"]
    if (read_json(screen)["source_signature"].get("source") != pin["source"]
            or original.get("expected_sha256") not in (None, checksum)
            or revision != pin["revision"] or Path(path).stat().st_size != size):
        raise ValueError("the resolved original does not match its frozen receipt")
    check_reference_file(path, checksum)
    metadata = {pdb: read_json(previous / "metadata.json")[pdb]}
    case = read_json(previous / "complete_holo_inputs.json")[system_id]
    selected = {
        "complete_holo_inputs.json": {system_id: case},
        "complete_pairs.json": {system_id: [pdb]},
        "sources.json": {pdb: pin},
        "metadata.json": metadata,
        "discovery_outcomes.json": {
            system_id: read_json(previous / "discovery_outcomes.json")[system_id],
        },
    }
    for name in INPUT_FILES:
        if name not in selected and (previous / name).is_file():
            selected[name] = read_json(previous / name)
    for name in ("holo_role_review.json", "reviewed_holo_complete_scope.json"):
        if name in selected:
            selected[name] = {k: v for k, v in selected[name].items() if k == system_id}
    selected["run.json"]["complete_assembly_cache"] = str(output / "complete_assembly_assets")
    selected["retry_registration.json"] = {
        "previous": str(previous), "previous_manifest_sha256": previous_manifest,
        "previous_timeout_receipt": str(note), "previous_timeout_sha256": previous_note,
        "previous_screen_sha256": previous_screen,
        "system_id": system_id, "candidate": pdb, "revision": revision, "original_sha256": checksum,
        "candidate_seconds": seconds,
    }
    output.mkdir(mode=0o700, parents=True)
    with writer_lock(output / ".site-writer.lock"):
        for name, value in selected.items():
            durable_json(output / name, value)
        frozen = {k: cfg[k] for k in ("max_assignments", "max_assemblies", "catalog", "code")}
        frozen["artifacts"] = {name: sha(output / name) for name in selected}
        durable_json(output / "complete_inputs.json", frozen)
        verify_complete_inputs(output)
        if (sha(note) != previous_note or sha(screen) != previous_screen
                or sha(previous / "complete_inputs.json") != previous_manifest):
            raise ValueError("previous relationship changed before retry")
        status = measure_one((output, system_id, pdb, pin, metadata, frozen["max_assignments"],
                              frozen["max_assemblies"]), check_deadline=candidate_deadline(seconds))
        if status == "PASS":
            def deliver(root, sid, candidate):
                return complete_receipt(root, sid, candidate, {pdb: pin}, metadata, frozen,
                                        check_deadline=candidate_deadline(seconds))
            publish_pair(output, system_id, pdb, deliver)
        index = live_index(output)
        durable_json(output / "controlled_use_index.json", index)
        result = {"system_id": system_id, "candidate": pdb, "status": status,
                  "readback_passed": bool(index["sites"][0]["first"]), "coordinate_gets": 0,
                  "index_sha256": sha(output / "controlled_use_index.json")}
        if (sha(note) != previous_note or sha(screen) != previous_screen
                or sha(previous / "complete_inputs.json") != previous_manifest):
            raise ValueError("previous relationship changed during retry")
        durable_json(output / "retry_result.json", result)
        return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("previous_complex_run", type=Path)
    parser.add_argument("new_output", type=Path)
    parser.add_argument("system_id")
    parser.add_argument("pdb")
    parser.add_argument("--seconds", type=int, required=True)
    args = parser.parse_args()
    print(json.dumps(retry_candidate(args.previous_complex_run, args.new_output, args.system_id,
                                    args.pdb.upper(), args.seconds), sort_keys=True))


if __name__ == "__main__":
    main()
