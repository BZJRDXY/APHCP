"""Read historical Apo observations under the current versioned use decisions."""

import argparse
import hashlib
import json
import math
import os
from datetime import datetime, timezone
from pathlib import Path


class UsePolicyError(RuntimeError):
    """A registered decision artifact is temporarily unavailable or does not match."""

    def __init__(self, reason, path, expected=None):
        expected = expected if isinstance(expected, dict) else {}
        self.reason = reason
        self.path = str(path)
        self.expected_sha256 = expected.get("sha256")
        self.expected_version = expected.get("version")
        super().__init__(f"{reason}: {path}")

    def as_receipt(self):
        return {"status": "RETRYABLE_TECHNICAL", "reason": self.reason, "path": self.path,
                "expected_sha256": self.expected_sha256, "expected_version": self.expected_version}


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def holo_key(identity):
    return {
        "revision": identity["revision"],
        "sha256": identity["source_sha256"],
        "assembly": identity["assembly"],
        "models": identity["model_scope"],
        "ligand": identity["target_residue_instances"],
    }


def apo_key(pdb, original, observation):
    return {"pdb": pdb, "revision": original["revision"], "sha256": original["sha256"],
            **{k: observation[k] for k in ("assembly", "model", "instance")}}


class UseDecisions:
    def __init__(self, document=None, binding=None):
        self.binding = binding
        self.version = None
        self.rules = {}
        if document is None:
            return
        if document["schema_version"] != 1 or not document["version"]:
            raise ValueError("invalid Apo use decisions version")
        self.version = document["version"]
        now = datetime.now(timezone.utc)
        for rule in document["decisions"]:
            if datetime.fromisoformat(rule["effective_utc"]) > now:
                continue
            if (rule["use"] != "EMPTY_SITE_APO" or not rule["reason"]
                    or rule["status"] not in {"EXCLUDED", "HOLD_COMPLETE_INTERFACE"}
                    or (rule["status"] == "EXCLUDED" and not rule.get("apo"))):
                raise ValueError("invalid Apo use decision")
            self.rules.setdefault(rule["system_id"], []).append(rule)

    def decide(self, sid, identity, candidate=None):
        matching = []
        for rule in self.rules.get(sid, ()):
            if rule["holo"] == holo_key(identity) and ("apo" not in rule or rule["apo"] == candidate):
                matching.append(rule)
        # An exact exclusion wins over a site-wide hold. Preserve local observations either way.
        match = next((r for r in matching if r["status"] == "EXCLUDED"), matching[0] if matching else None)
        return {
            "status": match["status"] if match else "ELIGIBLE",
            "reason": match["reason"] if match else None,
            "evidence_version": self.version,
        }

    def with_projection(self, decision, projection):
        if self.binding is not None and decision["status"] == "ELIGIBLE":
            if projection == "UNLOCATABLE":
                return dict(decision, status="HOLD_TARGET_PROJECTION", reason="TARGET_PROJECTION_UNLOCATABLE")
            if projection == "MEASURED_OVERLAP":
                return dict(decision, status="EXCLUDED", reason="PROJECTED_TARGET_OVERLAP")
        return decision

    def record(self, record, audit):
        candidate = apo_key(record["candidate"], record["apo_original"], record["apo_observation"])
        decision = self.decide(record["system_id"], record["holo_identity"], candidate)
        projection = audit.get("target_projection")
        if projection is None:
            # Frozen receipts before the tri-state field used a null fit even for
            # successfully written observations. This is evidence of a missing measurement.
            rmsd = audit.get("local_ca_rmsd_independent_A")
            projection = ("UNLOCATABLE" if rmsd is None or not math.isfinite(rmsd) else
                          "MEASURED_OVERLAP" if audit.get("projected_ligand_clashes") else "MEASURED_NO_OVERLAP")
        if projection not in {"UNLOCATABLE", "MEASURED_OVERLAP", "MEASURED_NO_OVERLAP"}:
            raise ValueError("unknown Apo projection status")
        return dict(record, target_projection=projection, empty_site_use=self.with_projection(decision, projection))

    def receipt(self, raw):
        if len(raw["records"]) != len(raw["audits"]):
            raise ValueError("Apo receipt record and audit lengths differ")
        observations = [self.record(record, audit) for record, audit in zip(raw["records"], raw["audits"])]
        mask = [record["empty_site_use"]["status"] == "ELIGIBLE" for record in observations]
        return dict(raw, records=[r for r, keep in zip(observations, mask) if keep],
                    audits=[a for a, keep in zip(raw["audits"], mask) if keep],
                    use_observations=observations, use_evidence_version=self.version,
                    use_evidence_binding=self.binding)

    def screen(self, raw, identity):
        result = dict(raw)
        if raw["status"] == "PASS" and (self.binding is not None or raw["system_id"] in self.rules):
            rows = []
            for copy in raw["copies"]:
                key = apo_key(raw["pdb"], {"revision": raw["input"]["revision"],
                                          "sha256": raw["input"]["source_sha256"]}, copy)
                decision = self.decide(raw["system_id"], identity, key)
                rmsd = copy["geometry"].get("pocket_after_pocket_fit_A")
                if rmsd is None or not math.isfinite(rmsd):
                    decision = self.with_projection(decision, "UNLOCATABLE")
                rows.append(dict(copy, empty_site_use=decision))
            result["use_observations"] = rows
            result["copies"] = [row for row in rows if row["empty_site_use"]["status"] == "ELIGIBLE"]
            if not result["copies"]:
                result["status"] = "USE_WITHHELD"
        return result


def current_decisions(root, path=None, *, expected=None, required=False):
    config = root / "run.json"
    online = root / "online_policy.json"
    try:
        registered = read_json(config).get("use_decisions") if config.is_file() else None
        frozen = read_json(online).get("use_decisions") if online.is_file() else None
    except (OSError, ValueError, AttributeError) as exc:
        raise UsePolicyError("USE_POLICY_REGISTRATION_UNREADABLE", root, expected) from exc
    if frozen is not None and registered is None:
        raise UsePolicyError("USE_POLICY_UNREGISTERED", config, frozen)
    binding = expected if expected is not None else registered
    if (registered is not None and registered != binding) or (frozen is not None and frozen != binding):
        raise UsePolicyError("USE_POLICY_REGISTRATION_MISMATCH", config, frozen or expected)
    if binding is None and required:
        raise UsePolicyError("USE_POLICY_UNREGISTERED", config)
    if binding is not None and (
        not isinstance(binding, dict) or not isinstance(binding.get("version"), str)
        or not binding["version"] or not isinstance(digest := binding.get("sha256"), str)
        or len(digest) != 64 or any(c not in "0123456789abcdef" for c in digest)
    ):
        raise UsePolicyError("USE_POLICY_INVALID_REGISTRATION", config, binding)

    configured = path or os.environ.get("APHCP_APO_USE_DECISIONS")
    receipt = Path(configured) if configured else root / "use_decisions.json"
    try:
        content = receipt.read_bytes()
    except FileNotFoundError as exc:
        if binding is None and configured is None:
            # Historical development runs can still be reproduced. Official
            # consumers and the first-batch launch require a registered binding.
            return UseDecisions()
        raise UsePolicyError("USE_POLICY_MISSING", receipt, binding) from exc
    except OSError as exc:
        raise UsePolicyError("USE_POLICY_UNREADABLE", receipt, binding) from exc
    if binding is not None and hashlib.sha256(content).hexdigest() != binding["sha256"]:
        raise UsePolicyError("USE_POLICY_HASH_MISMATCH", receipt, binding)
    try:
        document = json.loads(content)
        if binding is not None and document["version"] != binding["version"]:
            raise UsePolicyError("USE_POLICY_VERSION_MISMATCH", receipt, binding)
        return UseDecisions(document, binding=binding)
    except (ValueError, TypeError, KeyError) as exc:
        raise UsePolicyError("USE_POLICY_INVALID", receipt, binding) from exc


def verified_view(root, sid, pdb):
    path = root / "by_site" / sid.replace(":", "_") / "deliveries" / (pdb + ".verified.json")
    return current_decisions(root).receipt(read_json(path))


def current_index(root, decisions):
    sites = {sid: {"system_id": sid, "first": None, "qualified_pairs": 0, "qualified_copies": 0}
             for sid in read_json(root / "discovery_outcomes.json")}
    for path in sorted(root.glob("by_site/*/deliveries/*.verified.json")):
        raw = read_json(path)
        receipt = decisions.receipt(raw)
        row = sites[raw["system_id"]]
        for record in receipt["use_observations"]:
            decision = record["empty_site_use"]
            if decision["status"] != "ELIGIBLE":
                row.setdefault("withheld", []).append({
                    "pdb": raw["pdb"], "observation": record["apo_observation"], **decision})
        if not receipt["records"]:
            continue
        row["qualified_pairs"] += 1
        row["qualified_copies"] += len(receipt["records"])
        stamp = {"historical_verified_utc": raw["verified_utc"], "pdb": raw["pdb"],
                 "receipt": str(path), "eligible_instances": [r["apo_observation"] for r in receipt["records"]]}
        previous = row["first"]
        if previous is None or (stamp["historical_verified_utc"], stamp["pdb"]) < (
                previous["historical_verified_utc"], previous["pdb"]):
            row["first"] = stamp
    return {"use_evidence_version": decisions.version, "use_evidence_binding": decisions.binding,
            "sites": list(sites.values())}


def controlled_record(legacy_receipt, observation, decisions):
    """Resolve a verified copy before opening any derived asset."""
    return _controlled_record(read_json(legacy_receipt), observation, decisions, legacy_receipt)


def _controlled_record(raw, observation, decisions, source):
    if decisions.binding is None:
        raise UsePolicyError("USE_POLICY_UNREGISTERED", source)
    receipt = decisions.receipt(raw)
    records = [r for r in receipt["use_observations"] if r["apo_observation"] == observation]
    if len(records) != 1:
        raise ValueError("downstream Apo locator does not specify one verified copy")
    record = records[0]
    if record["empty_site_use"]["status"] != "ELIGIBLE":
        raise ValueError(record["empty_site_use"]["status"] + ": " + record["empty_site_use"]["reason"])
    return record


def controlled_locator(root, selection, decisions):
    """Revalidate the retained MFD selection before opening any derived input."""
    parts = selection["system_id"].split(":")
    pdb = selection["candidate"]
    if (len(parts) != 3 or parts[0] != "holo" or not all(p.isalnum() for p in parts)
            or len(pdb) != 4 or not pdb.isalnum()):
        raise ValueError("invalid APHCP source locator")
    path = root / "by_site" / "_".join(parts) / "deliveries" / (pdb + ".verified.json")
    content = path.read_bytes()
    if hashlib.sha256(content).hexdigest() != selection["pair_sha256"]:
        raise ValueError("retained MFD receipt hash differs")
    record = _controlled_record(json.loads(content), selection["copy"], decisions, path)
    if record["system_id"] != selection["system_id"] or record["candidate"] != pdb:
        raise ValueError("retained MFD receipt belongs to another observation")
    return record


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", type=Path, required=True)
    parser.add_argument("--decisions", type=Path)
    parser.add_argument("--binding", type=Path, help="Frozen version and SHA-256 for a historical Run")
    lookup = parser.add_mutually_exclusive_group()
    lookup.add_argument("--receipt", type=Path)
    parser.add_argument("--observation", type=json.loads)
    lookup.add_argument("--legacy-locator", type=json.loads,
                        help="JSON entry from a retained MultiFlowDock selection")
    args = parser.parse_args()
    try:
        binding = None
        if args.binding is not None:
            try:
                binding = read_json(args.binding)
            except (OSError, ValueError) as exc:
                raise UsePolicyError("USE_POLICY_REGISTRATION_UNREADABLE", args.binding) from exc
            if binding is None:
                raise UsePolicyError("USE_POLICY_INVALID_REGISTRATION", args.binding)
        decisions = current_decisions(args.run, args.decisions, expected=binding, required=True)
        if args.legacy_locator is not None:
            result = controlled_locator(args.run, args.legacy_locator, decisions)
        elif args.receipt is not None:
            result = controlled_record(args.receipt, args.observation, decisions)
        else:
            result = current_index(args.run, decisions)
    except UsePolicyError as error:
        parser.exit(2, json.dumps(error.as_receipt()) + "\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
