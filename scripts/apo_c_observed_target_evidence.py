"""Reverify observed-atom evidence separately from all standard Apo delivery paths."""

import argparse
import re
from pathlib import Path

from apo_c_complete_site import (
    READBACK_TOLERANCE_A,
    complete_configuration_digest,
    holo_case,
    measure,
    same_readback_evidence,
    source_signature,
    verify_complete_inputs,
)
from apo_c_pilot import now, read_json, sha
from apo_c_site_run import digest, site_path, writer_lock
from apo_c_use_decisions import apo_key, resolve_publication
from holo_archive_runtime import durable_json


def confirm_observed_target_evidence(root, sid, pdb, *, construct_footprint=False):
    field = "construct_footprint_evidence" if construct_footprint else "observed_target_evidence"
    output_dir = site_path(root, sid) / field
    if not re.fullmatch("[A-Z0-9]{4}", pdb):
        raise ValueError("invalid observed target candidate")
    cfg = verify_complete_inputs(root)
    registration = complete_configuration_digest(root)
    if pdb not in read_json(root / "complete_pairs.json").get(sid, ()):
        raise ValueError("observed target candidate was not registered for this Holo")
    source_path = root / "resolved_sources.json"
    if not source_path.is_file():
        source_path = root / "sources.json"
    pin = read_json(source_path)[pdb]
    metadata = read_json(root / "metadata.json")[pdb]
    site = site_path(root, sid)
    screen_path = site / "screen" / pdb / "screen.json"
    with writer_lock(output_dir / (pdb + ".lock")):
        fingerprint = sha(screen_path)
        measured = read_json(screen_path)
        observed = measured.get(field)
        if not observed or not observed["observations"]:
            raise ValueError("no observed target measurements are available")
        binding = digest({"sid": sid, "pdb": pdb, "metadata": metadata, "revision": pin["revision"],
                          "manifest": registration, "assignments": cfg["max_assignments"],
                          "assemblies": cfg["max_assemblies"]})
        if (measured["complete_binding"] != binding or measured["source_signature"] != source_signature(pin)
                or measured["system_id"] != sid or measured["pdb"] != pdb):
            raise ValueError("observed target measurement does not match its frozen inputs")
        selected = {item["assembly"] for item in observed["observations"]}
        policy_root, decisions = resolve_publication(root)
        holo_case.cache_clear()
        reread = measure(root, sid, pdb, pin, metadata, cfg["max_assignments"], cfg["max_assemblies"],
                         independent=True, selected_assemblies=selected)
        counterpart = reread.get(field)
        if (not counterpart or not same_readback_evidence(observed["scope"], counterpart["scope"])
                or not same_readback_evidence(measured["candidate_source"], reread.get("candidate_source"))
                or registration != complete_configuration_digest(root) or fingerprint != sha(screen_path)):
            raise ValueError("observed target evidence differs on original readback")
        def observation_key(item):
            return item["assembly"], item["model"], tuple(map(tuple, item["assignment"]))

        remeasured = {observation_key(item):item["measurement"] for item in counterpart["observations"]}
        if (len(remeasured) != len(counterpart["observations"])
                or remeasured.keys() != {observation_key(item) for item in observed["observations"]}
                or len(remeasured) != len(observed["observations"])):
            raise ValueError("observed target assignments differ on original readback")
        current_root, current = resolve_publication(root)
        if policy_root != current_root or decisions.binding != current.binding:
            raise ValueError("current Apo use decisions changed during observed target readback")
        case, _, _, _ = holo_case(root, sid)
        observations = []
        disagreements = []
        for item in observed["observations"]:
            measured_here = item["measurement"]
            fresh = remeasured[observation_key(item)]
            if not same_readback_evidence(measured_here, fresh):
                fields = sorted(k for k in measured_here.keys() | fresh.keys()
                                if k not in measured_here or k not in fresh
                                or not same_readback_evidence(measured_here[k], fresh[k]))
                disagreements.append({k: item[k] for k in ("assembly", "model", "assignment")} |
                                     {"status": "READBACK_UNRESOLVED", "differing_fields": fields,
                                      "screen_status": measured_here["status"], "reread_status": fresh["status"]})
                continue
            register = [list(pair) for pair in item["assignment"]]
            candidate = {"assembly": item["assembly"], "model": item["model"], "instance": register[0][1],
                         "required_chain_assignment": register}
            eligibility = current.decide(sid, case["identity"], apo_key(pdb, reread["candidate_source"], candidate))
            if construct_footprint and eligibility["status"] != "ELIGIBLE":
                disagreements.append({k: item[k] for k in ("assembly", "model", "assignment")} |
                                     {"status": "CURRENT_USE_RESTRICTED", "decision": eligibility})
                continue
            observations.append(item | {"current_explicit_copy_decision": eligibility})
        output = output_dir / (pdb + ".evidence.json")
        kind = "construct_footprint_readback" if construct_footprint else "observed_target_geometry_readback"
        record = {"evidence_kind": kind, "system_id": sid, "pdb": pdb,
                  "holo_identity": case["identity"], "apo_original": reread["candidate_source"],
                  "scope": observed["scope"], "observations": observations, "readback_disagreements": disagreements,
                  "standard_delivery_licensed": False, "current_policy_binding": current.binding,
                  "screen_sha256": fingerprint, "run_binding_sha256": registration,
                  "readback_tolerance_A": READBACK_TOLERANCE_A}
        if output.is_file():
            previous = read_json(output)
            if same_readback_evidence(previous, record | {"readback_utc": previous["readback_utc"]}):
                return output
        durable_json(output, record | {"readback_utc": now()})
        return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    parser.add_argument("system_id")
    parser.add_argument("candidate")
    parser.add_argument("--construct-footprint", action="store_true",
                        help="verify the local target footprint with unresolved assembly interface effects")
    args = parser.parse_args()
    result = confirm_observed_target_evidence(args.run.resolve(), args.system_id, args.candidate,
                                               construct_footprint=args.construct_footprint)
    print(result, sha(result))


if __name__ == "__main__":
    main()
