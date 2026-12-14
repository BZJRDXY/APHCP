"""Read historical Apo observations under the current versioned use decisions."""

import argparse
import hashlib
import json
import math
import os
import re
from datetime import datetime, timezone
from pathlib import Path

from apo_c_pilot import sha
from apo_c_copy_route import ROUTE
from apo_c_component_routes import COFACTOR, CONFORMERS, MIXED, NONMETAL
from apo_c_site_guard import FACT_VERSION, NEIGHBORHOOD_VERSION, matching_site_fact


def has_measured_polymer_overlap(neighborhood):
    """Flag a close protein image spanning several target atoms in one conformer."""
    conformers = neighborhood.get("target_conformers", [])
    groups = [entry["groups"] for entry in conformers if isinstance(entry, dict)]
    return any(
        conformer["observed_competitor_atoms"] >= 2
        and conformer["probe_atoms_within_2A"] >= 1
        and conformer["probe_atoms_within_2_5A"] >= 3
        for group_set in groups or [neighborhood.get("groups", [])]
        for group in group_set if group["polymer"]
        for conformer in group["conformers"]
    )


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
    key = {"pdb": pdb, "revision": original["revision"], "sha256": original["sha256"],
           **{k: observation[k] for k in ("assembly", "model", "instance")}}
    if "required_chain_assignment" in observation:
        key["required_chain_assignment"] = observation["required_chain_assignment"]
    return key


def independent_observation_key(system_id, candidate, observation, pair_sha256):
    return system_id, candidate, json.dumps(observation, sort_keys=True, separators=(",", ":")), pair_sha256


def ambiguous_preparation(experiment, target_members):
    """An absence clause in a multi-stage protocol cannot establish direct use."""
    text = " ".join(str(value or "") for value in
                    (experiment.get("title"), *(experiment.get("growth_details") or ())))
    if re.search(r"\b(?:presence and absence|absence and presence|with and without|without and with)\b",
                 text, re.I):
        return True
    if not re.search(r"\b(?:without|absence of|no added|free of|devoid of)\b", text, re.I):
        return False
    if re.search(r"\b(?:then|subsequently|followed by|soaked|washed|transferred|exchanged)\b", text, re.I):
        return True
    for member in target_members:
        code = str(member[-1])
        if code and len(re.findall(r"(?<!\w)" + re.escape(code) + r"(?!\w)", text, re.I)) > 1:
            return True
    return False


def valid_sha256(checksum):
    return isinstance(checksum, str) and len(checksum) == 64 and all(c in "0123456789abcdef" for c in checksum)


class UseDecisions:
    def __init__(self, document=None, binding=None):
        self.binding = binding
        self.version = None
        self.rules = {}
        self.facts = ()
        self.experiment_conflicts = ()
        self.neighborhood_required = False
        self.independent_version = None
        self.independent_evidence_sha256 = None
        self.independent_positive = set()
        if document is None:
            return
        if document["schema_version"] != 1 or not document["version"]:
            raise ValueError("invalid Apo use decisions version")
        self.version = document["version"]
        independent = document.get("independent_apo_qualification")
        if independent is not None:
            if (binding is None or set(independent) != {"version", "review_sha256", "observations"}
                    or not isinstance(independent["version"], str) or not independent["version"]
                    or not valid_sha256(independent["review_sha256"])
                    or not isinstance(independent["observations"], list)):
                raise ValueError("invalid independent Apo approval registry")
            self.independent_version = independent["version"]
            self.independent_evidence_sha256 = independent["review_sha256"]
            for selection in independent["observations"]:
                if (set(selection) != {"system_id", "candidate", "copy", "pair_sha256"}
                        or not valid_sha256(selection["pair_sha256"]) or not isinstance(selection["copy"], dict)
                        or not {"assembly", "model", "instance"} <= selection["copy"].keys()):
                    raise ValueError("invalid independent Apo approval observation")
                key = independent_observation_key(selection["system_id"], selection["candidate"],
                                                  selection["copy"], selection["pair_sha256"])
                if key in self.independent_positive:
                    raise ValueError("repeated independent Apo approval observation")
                self.independent_positive.add(key)
        guards = document.get("site_guards", {})
        if guards.get("neighborhood") not in (None, NEIGHBORHOOD_VERSION):
            raise ValueError("unknown neighborhood evidence version")
        if guards.get("facts_version") not in (None, FACT_VERSION):
            raise ValueError("unknown candidate fact version")
        self.neighborhood_required = guards.get("neighborhood") == NEIGHBORHOOD_VERSION
        if guards.get("facts_version") == FACT_VERSION:
            self.facts = tuple(guards["occupied_facts"])
            self.experiment_conflicts = tuple(guards.get("experiment_conflicts", ()))
            for fact in (*self.facts, *self.experiment_conflicts):
                required_identity = {"pdb", "revision", "sha256", "assembly", "model", "instance"}
                footprint = {tuple(row) for row in fact["footprint"]}
                anchors = {tuple(row) for row in fact["anchors"]}
                if (set(fact["apo"]) != required_identity or not fact["id"] or not fact["evidence"]
                        or not anchors or not anchors <= footprint):
                    raise ValueError("invalid fixed candidate fact")
        now = datetime.now(timezone.utc)
        for rule in document["decisions"]:
            if datetime.fromisoformat(rule["effective_utc"]) > now:
                continue
            status = rule["status"]
            use = rule["use"]
            if (use not in {"EMPTY_SITE_APO", "DIRECT_UNBOUND"} or not rule["reason"]
                    or status not in {"EXCLUDED", "HOLD_COMPLETE_INTERFACE", "HOLD_INDEPENDENT_REVIEW"}
                    or (status in {"EXCLUDED", "HOLD_INDEPENDENT_REVIEW"} and not rule.get("apo"))
                    or (status == "HOLD_INDEPENDENT_REVIEW" and not rule.get("evidence"))
                    or (use == "DIRECT_UNBOUND" and (status != "EXCLUDED" or not rule.get("evidence")))):
                raise ValueError("invalid Apo use decision")
            self.rules.setdefault(rule["system_id"], []).append(rule)

    def independent_qualification(self, record, pair_sha256):
        key = independent_observation_key(record["system_id"], record["candidate"],
                                          record["apo_observation"], pair_sha256)
        return {
            "status": "APPROVED" if key in self.independent_positive else "NO_EXACT_APPROVAL",
            "evidence_version": self.independent_version,
            "review_sha256": self.independent_evidence_sha256,
        }

    def independently_reviewed_receipt(self, raw, pair_sha256):
        receipt = self.receipt(raw)
        for record in receipt["use_observations"]:
            record["independent_qualification"] = qualification = self.independent_qualification(record, pair_sha256)
            if qualification["status"] != "APPROVED" and record["empty_site_use"]["status"] == "ELIGIBLE":
                record["empty_site_use"] = record["empty_site_use"] | {
                    "status": "HOLD_INDEPENDENT_APPROVAL_REQUIRED", "reason": "NO_EXACT_INDEPENDENT_APPROVAL",
                }
        receipt["records"] = [r for r in receipt["use_observations"] if r["empty_site_use"]["status"] == "ELIGIBLE"]
        return receipt

    def decide(self, sid, identity, candidate=None, *, use="EMPTY_SITE_APO"):
        matching = []
        for rule in self.rules.get(sid, ()):
            if (rule["use"] == use and rule["holo"] == holo_key(identity)
                    and ("apo" not in rule or rule["apo"] == candidate)):
                matching.append(rule)
        priority = {"EXCLUDED": 0, "HOLD_INDEPENDENT_REVIEW": 1, "HOLD_COMPLETE_INTERFACE": 2}
        match = min(matching, key=lambda rule: priority[rule["status"]], default=None)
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
        required = candidate.get("required_chain_assignment")
        readback = audit.get("complete_site_readback", {})
        if required or record.get("scope") == "complete_target_and_required_copies_v1" or readback:
            members = record["holo_identity"]["target_residue_instances"]
            chains = {r[0] for r in record["holo_identity"]["binding_instances"]}
            pairs = {a:b for a,b in required or ()}
            target = {(r[0],r[1],r[4],str(r[5]),r[6]) for r in members}
            observed = {(r["instance"],r["label_asym"],r["author_chain"],str(r["author_seq"]),r["component"])
                        for r in record.get("holo_target_members",())}
            mapping = record["mapped_site"]
            complete = (bool(required) and set(pairs) == chains and len(pairs) == len(required)
                        and len(set(pairs.values())) == len(pairs) and observed == target
                        and {row.get("holo_instance") for row in mapping} == chains
                        and all(pairs.get(row["holo_instance"]) == row.get("candidate_instance") for row in mapping)
                        and readback.get("required_chain_count") == len(chains)
                        and readback.get("target_member_count") == len(members)
                        and readback.get("same_map") and readback.get("full_target")
                        and record.get("complete_target_scope",{}).get("complete"))
            if not complete and decision["status"] == "ELIGIBLE":
                decision = dict(decision, status="HOLD_COMPLETE_INTERFACE", reason="COMPLETE_SITE_READBACK_INCOMPLETE")
        fixed_checks = [candidate]
        if required:
            fixed_checks.extend({k:v for k,v in candidate.items() if k!="required_chain_assignment"} | {"instance":copy}
                                for copy in pairs.values())
        if decision["status"] == "ELIGIBLE" and (self.facts or self.experiment_conflicts):
            mapping = record["mapped_site"]
            if required:
                mapping = [x | {"author_chain":x["candidate_author_chain"],"author_seq":x["candidate_author_seq"],
                            "component":x["candidate_component"],"observed_positive_heavy_atoms":1,
                            "same_residue_component":x["holo_component"]==x["candidate_component"]} for x in mapping]
            if fact := next((f for key in fixed_checks if (f:=matching_site_fact(self.facts,key,mapping))),None):
                decision = dict(decision, status="EXCLUDED", reason="EXPERIMENTAL_OCCUPIED_SITE_FACT",
                                candidate_site_fact=fact)
            elif fact := next((f for key in fixed_checks if (f:=matching_site_fact(self.experiment_conflicts,key,mapping))),None):
                decision = dict(decision, status="HOLD_EXPERIMENT_CONFLICT", reason="EXPERIMENT_STATE_CONFLICT",
                                candidate_site_fact=fact)
        routed = record.get("readback_route")
        cofactor_unresolved = routed == COFACTOR and (
            not self.neighborhood_required or not audit.get("retained_cofactor"))
        measured = self.neighborhood_required and audit.get("neighborhood_version") == NEIGHBORHOOD_VERSION
        candidate_neighborhood = audit.get("candidate_neighborhood", {})
        candidate_scope = candidate_neighborhood.get("status")
        holo_scope = audit.get("holo_neighborhood", {}).get("status")
        expected_scope = "ALL_REQUIRED_RECEPTORS_SCOPE_OBSERVED" if required else "SINGLE_RECEPTOR_SCOPE_OBSERVED"
        if decision["status"] == "ELIGIBLE":
            if measured and holo_scope == "ADDITIONAL_POLYMER_SCOPE_REVIEW":
                decision = dict(decision, status="HOLD_COMPLETE_INTERFACE", reason="HOLO_ADDITIONAL_POLYMER_SCOPE")
            elif measured and candidate_scope == "OBSERVED_COMPETING_NEIGHBORHOOD":
                decision = dict(decision, status="EXCLUDED", reason="OBSERVED_COMPETING_NEIGHBORHOOD")
            elif measured and has_measured_polymer_overlap(candidate_neighborhood):
                decision = dict(decision, status="HOLD_NEIGHBORHOOD", reason="MEASURED_POLYMER_OVERLAP_REQUIRES_REVIEW")
            elif record.get("peripheral_surface_check_required") and (
                    not measured or not (audit.get("peripheral_surface_readback") or {}).get("separated")):
                decision = dict(decision, status="HOLD_NEIGHBORHOOD", reason="PERIPHERAL_SURFACE_READBACK_UNRESOLVED")
            elif routed == NONMETAL and (not measured or audit.get("nonmetal_readback",{}).get("status") !=
                                         "OBSERVED_PERIPHERAL_NONMETAL"):
                decision = dict(decision, status="HOLD_NEIGHBORHOOD", reason="NONMETAL_CONFORMERS_UNRESOLVED")
            elif routed == CONFORMERS and (not measured or audit.get("complete_conformer_readback", {}).get("status")
                                           != "NO_COMPETING_NEIGHBORHOOD_OBSERVED"):
                decision = dict(decision, status="HOLD_NEIGHBORHOOD", reason="CANDIDATE_CONFORMERS_UNRESOLVED")
            elif cofactor_unresolved:
                decision = dict(decision, status="HOLD_NEIGHBORHOOD", reason="RETAINED_COFACTOR_NOT_ESTABLISHED")
            elif routed == MIXED and not self.neighborhood_required:
                decision = dict(decision, status="HOLD_NEIGHBORHOOD", reason="MIXED_COMPONENT_EVIDENCE_INCOMPLETE")
            elif self.neighborhood_required and (
                    not measured or candidate_scope != "NO_COMPETING_NEIGHBORHOOD_OBSERVED"
                    or holo_scope != expected_scope):
                decision = dict(decision, status="HOLD_NEIGHBORHOOD", reason="NEIGHBORHOOD_EVIDENCE_INCOMPLETE")
        if cofactor_unresolved:
            decision = dict(decision, retained_cofactor_status="NOT_ESTABLISHED")
        if record.get("readback_route") == ROUTE and decision["status"] == "ELIGIBLE":
            clearance = audit.get("copy_route_clearance", {}).get("status")
            if clearance != "OBSERVED_PERIPHERAL_POLYMER":
                decision = dict(decision, status="HOLD_NEIGHBORHOOD", reason="ASSEMBLY_POLYMER_PROXIMITY_UNRESOLVED")
        if routed == MIXED and decision["status"] == "ELIGIBLE":
            clearance = audit.get("mixed_component_clearance", {})
            if (clearance.get("status") != "OBSERVED_PERIPHERAL_POLYMER"
                    or not clearance.get("observed_component_atoms_complete")):
                decision = dict(decision, status="HOLD_NEIGHBORHOOD", reason="MIXED_COMPONENT_EVIDENCE_INCOMPLETE")
        projection = audit.get("target_projection")
        if projection is None:
            # Frozen receipts before the tri-state field used a null fit even for
            # successfully written observations. This is evidence of a missing measurement.
            rmsd = audit.get("local_ca_rmsd_independent_A")
            projection = ("UNLOCATABLE" if rmsd is None or not math.isfinite(rmsd) else
                          "MEASURED_OVERLAP" if audit.get("projected_ligand_clashes") else "MEASURED_NO_OVERLAP")
        if projection not in {"UNLOCATABLE", "MEASURED_OVERLAP", "MEASURED_NO_OVERLAP"}:
            raise ValueError("unknown Apo projection status")
        direct = self.decide(record["system_id"], record["holo_identity"], candidate, use="DIRECT_UNBOUND")
        experiment = record.get("candidate_experiment", {})
        if direct["status"] == "ELIGIBLE":
            if experiment.get("status") == "CONFLICT":
                direct = dict(direct, status="EXCLUDED", reason="DEPOSITED_EXPERIMENT_CONFLICT")
            elif (experiment.get("status") != "EXPLICIT_UNBOUND" or not experiment.get("evidence")
                  or experiment.get("preparation_conflicts_or_unresolved_additions")):
                direct = dict(direct, status="NOT_ESTABLISHED", reason="NO_EXPLICIT_UNBOUND_EVIDENCE")
            elif ambiguous_preparation(experiment, record["holo_identity"]["target_residue_instances"]):
                direct = dict(direct, status="NOT_ESTABLISHED", reason="MULTIPLE_PREPARATION_CONDITIONS")
        return dict(record, target_projection=projection, empty_site_use=self.with_projection(decision, projection),
                    direct_unbound_use=direct)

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
    """Load the Run's immutable measurement policy; current eligibility follows the curation pointer."""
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


def current_consumer(root, decisions=None):
    """Reopen the registered curation view at consumption time, including retained locators."""
    root = root.resolve()
    # Early locators may retain the ordinary lane's original path. Once the
    # mixed window has a final release, revalidate those against its policy.
    child = root.parent if root.name.startswith("current_consumption_v") else root
    mixed = child.parent
    if (child.name == "ordinary" and (mixed / "ordinary_available.json").is_file()
            and (os.path.lexists(mixed / "current_consumption.json")
                 or any(mixed.glob("current_consumption_v*"))
                 or os.path.lexists(mixed / ".current-consumption-required"))):
        return current_consumer(mixed)
    local = root / "current_consumption.json"
    local_required = root / ".current-consumption-required"
    inline = (os.path.lexists(local) or os.path.lexists(local_required)
              or any(root.glob("current_consumption_v*")))
    registration = local if inline else root.parent / "current_consumption.json"
    curation_view = root.name.startswith("current_consumption_v")
    if not inline and root.name != "actual" and not curation_view:
        return root, decisions if decisions is not None else current_decisions(root)
    if not os.path.lexists(registration):
        if inline or curation_view or any(root.parent.glob("current_consumption_v*")):
            raise UsePolicyError("CURRENT_CONSUMPTION_MISSING", registration)
        return root, decisions if decisions is not None else current_decisions(root)
    try:
        view = read_json(registration)
        target = Path(view["current_consumption_root"])
        if (target.parent != registration.parent or target.resolve(strict=True) != target
                or not target.name.startswith("current_consumption_v")
                or not isinstance(view["policy"], dict)):
            raise ValueError("invalid curation view root")
        recognized = inline or root == target or root.name == "actual" or root.name in view.get("supersedes", [])
        if not recognized:
            raise ValueError("curation root does not recognize the retained view")
        current = current_decisions(target, expected=view["policy"], required=True)
        if root != target:
            stored_sites, current_sites = (p / "discovery_outcomes.json" for p in (root,target))
            if (stored_sites.resolve(strict=True) != current_sites.resolve(strict=True)
                    and sha(stored_sites) != sha(current_sites)):
                raise ValueError("curation view Holo scope differs from execution")
    except UsePolicyError:
        raise
    except (OSError, ValueError, TypeError, KeyError) as exc:
        raise UsePolicyError("CURRENT_CONSUMPTION_UNREADABLE", registration) from exc
    return target, current


def readback_pending(path, raw):
    technical=path.resolve().with_name(raw["pdb"] + ".technical.json")
    return technical.is_file() and read_json(technical).get("screen_sha256")==raw.get("screen_sha256")


def stored_receipt(root, sid, pdb):
    """The stored observation may predate the current eligibility decision."""
    path = root / "by_site" / sid.replace(":", "_") / "deliveries" / (pdb + ".verified.json")
    raw = read_json(path)
    if (raw["system_id"], raw["pdb"]) != (sid, pdb):
        raise ValueError("stored Apo receipt belongs to another observation")
    return raw


def verified_view(root, sid, pdb, *, require_independent=False):
    target, policy = current_consumer(root)
    path=target / "by_site" / sid.replace(":","_") / "deliveries" / (pdb + ".verified.json")
    content = path.read_bytes()
    raw = json.loads(content)
    if (raw["system_id"], raw["pdb"]) != (sid, pdb):
        raise ValueError("stored Apo receipt belongs to another observation")
    if readback_pending(path,raw):
        raise UsePolicyError("PAIR_READBACK_RETRYABLE",path)
    if require_independent:
        return policy.independently_reviewed_receipt(raw, hashlib.sha256(content).hexdigest())
    return policy.receipt(raw)


def resolve_publication(root):
    """Select current eligibility, with writes still going to the execution root."""
    return current_consumer(root)



def live_index(root, *, require_independent=False):
    target, policy = resolve_publication(root)
    return current_index(target, policy, require_independent=require_independent)



def current_index(root, decisions, *, require_independent=False, direct_unbound=False, review=None):
    """Rebuild at the explicitly supplied version. Normal use resolves live_index first."""
    sites = {sid: {"system_id": sid, "first": None, "qualified_pairs": 0, "qualified_copies": 0,
                   **({'holo_ligand_role': data['holo_ligand_role']} if 'holo_ligand_role' in data else {})}
             for sid,data in read_json(root / "discovery_outcomes.json").items()}
    for path in sorted(root.glob("by_site/*/deliveries/*.verified.json")):
        content = path.read_bytes()
        raw = json.loads(content)
        if readback_pending(path,raw):
            continue
        receipt = (decisions.independently_reviewed_receipt(raw, hashlib.sha256(content).hexdigest())
                   if require_independent else decisions.receipt(raw))
        row = sites[raw["system_id"]]
        if 'holo_ligand_role' in row and any(r.get('holo_ligand_role') != row['holo_ligand_role']
                                             for r in receipt['records']):
            raise ValueError('copy role annotation differs from the frozen Holo catalog')
        for record in receipt["use_observations"]:
            decision = record["empty_site_use"]
            if decision["status"] != "ELIGIBLE":
                row.setdefault("withheld", []).append({
                    "pdb": raw["pdb"], "observation": record["apo_observation"], **decision})
        eligible = receipt["records"]
        if review is not None:
            retained = []
            for observation in eligible:
                if review.restricted(observation):
                    row.setdefault("withheld", []).append({
                        "pdb": raw["pdb"], "observation": observation["apo_observation"],
                        "status": "HOLD_ADDITIONAL_REVIEW", "reason": "UNRESOLVED_SCOPE",
                        "evidence_version": review.digest})
                else:
                    retained.append(observation)
            eligible = retained
        if direct_unbound:
            eligible = [r for r in eligible if r["direct_unbound_use"]["status"] == "ELIGIBLE"]
        if not eligible:
            continue
        row["qualified_pairs"] += 1
        row["qualified_copies"] += len(eligible)
        stamp = {"historical_verified_utc": raw["verified_utc"], "pdb": raw["pdb"],
                 "receipt": str(path), "eligible_instances": [r["apo_observation"] for r in eligible]}
        previous = row["first"]
        if previous is None or (stamp["historical_verified_utc"], stamp["pdb"]) < (
                previous["historical_verified_utc"], previous["pdb"]):
            row["first"] = stamp
    index = {"use_evidence_version": decisions.version, "use_evidence_binding": decisions.binding,
             "sites": list(sites.values())}
    if direct_unbound:
        index["use"] = "DIRECT_UNBOUND"
    if review is not None:
        review.validate()
        index["additional_review_sha256"] = review.digest
    if require_independent:
        index["independent_qualification"] = {"required": True, "evidence_version": decisions.independent_version,
                                               "review_sha256": decisions.independent_evidence_sha256}
    return index


def controlled_record(legacy_receipt, observation, decisions, *, require_independent=False):
    """Resolve a verified copy before opening any derived asset."""
    if (len(legacy_receipt.parents) >= 4 and legacy_receipt.parent.name == "deliveries"
            and legacy_receipt.parents[2].name == "by_site"):
        root = legacy_receipt.parents[3]
        target, decisions = current_consumer(root, decisions)
        legacy_receipt = target / legacy_receipt.relative_to(root)
    content = legacy_receipt.read_bytes()
    record = _controlled_record(json.loads(content), observation, decisions, legacy_receipt)
    return require_independent_approval(record, decisions, content) if require_independent else record


def require_independent_approval(record, decisions, receipt_content):
    qualification = decisions.independent_qualification(record, hashlib.sha256(receipt_content).hexdigest())
    if qualification["status"] != "APPROVED":
        raise ValueError("HOLD_INDEPENDENT_APPROVAL_REQUIRED: NO_EXACT_INDEPENDENT_APPROVAL")
    return record | {"independent_qualification": qualification}


def _controlled_record(raw, observation, decisions, source):
    if decisions.binding is None:
        raise UsePolicyError("USE_POLICY_UNREGISTERED", source)
    if readback_pending(source,raw):
        raise UsePolicyError("PAIR_READBACK_RETRYABLE",source)
    receipt = decisions.receipt(raw)
    records = [r for r in receipt["use_observations"] if r["apo_observation"] == observation]
    if len(records) != 1:
        raise ValueError("downstream Apo locator does not specify one verified copy")
    record = records[0]
    if record["empty_site_use"]["status"] != "ELIGIBLE":
        raise ValueError(record["empty_site_use"]["status"] + ": " + record["empty_site_use"]["reason"])
    return record


def controlled_locator(root, selection, decisions, *, require_independent=False, direct_unbound=False, review=None):
    """Revalidate the retained MFD selection before opening any derived input."""
    root, decisions = current_consumer(root, decisions)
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
    if direct_unbound and record["direct_unbound_use"]["status"] != "ELIGIBLE":
        raise ValueError("DIRECT_UNBOUND: " + record["direct_unbound_use"]["reason"])
    if review is not None:
        if review.restricted(record):
            raise ValueError("HOLD_ADDITIONAL_REVIEW")
        review.validate()
    return require_independent_approval(record, decisions, content) if require_independent else record


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", type=Path, required=True)
    parser.add_argument("--decisions", type=Path)
    parser.add_argument("--require-independent-approval", action="store_true",
                        help="require current eligibility and an independently approved exact observation")
    parser.add_argument("--historical-index",action="store_true",
                        help="report frozen research history under the explicitly registered Run policy")
    parser.add_argument("--binding", type=Path, help="Frozen version and SHA-256 for a historical Run")
    lookup = parser.add_mutually_exclusive_group()
    lookup.add_argument("--receipt", type=Path)
    parser.add_argument("--observation", type=json.loads)
    lookup.add_argument("--legacy-locator", type=json.loads,
                        help="JSON entry from a retained MultiFlowDock selection")
    args = parser.parse_args()
    if args.historical_index and (args.legacy_locator is not None or args.receipt is not None):
        parser.error("historical indexing cannot be used to retrieve a pair")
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
            result = controlled_locator(args.run, args.legacy_locator, decisions,
                                        require_independent=args.require_independent_approval)
        elif args.receipt is not None:
            result = controlled_record(args.receipt, args.observation, decisions,
                                       require_independent=args.require_independent_approval)
        else:
            root, decisions = (args.run,decisions) if args.historical_index else current_consumer(args.run,decisions)
            result = current_index(root, decisions, require_independent=args.require_independent_approval)
    except UsePolicyError as error:
        parser.exit(2, json.dumps(error.as_receipt()) + "\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
