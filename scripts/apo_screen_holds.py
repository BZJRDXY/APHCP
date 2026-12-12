"""Describe work remaining, without changing any scientific eligibility decision."""
from collections import defaultdict
import zlib

from apo_c_screen_evidence import read_screen_evidence

ACTIONS = {
    "assembly_capacity": "review_assembly_capacity",
    "source_capacity": "review_source_capacity",
    "residue_ambiguity": "review_residue_identity",
    "projection_unlocatable": "review_target_projection",
    "metadata_timeout": "recover_metadata_response",
    "source_or_readback": "recover_source_or_readback",
}


def projection_hold(result, policy, identity):
    if result["status"] != "PASS":
        return None
    evaluated = policy.screen(result, identity)
    flags = [row for row in evaluated.get("use_observations", ())
             if row["empty_site_use"]["status"] == "HOLD_TARGET_PROJECTION"]
    if not flags:
        return None
    return {"unlocatable_copies": len(flags),
            "all_unlocatable": len(flags) == len(result["copies"]),
            "mapped_ca_counts": sorted({row["geometry"].get("pocket_ca_count") for row in flags
                                        if type(row["geometry"].get("pocket_ca_count")) is int})}


def classify_issue(reason):
    if reason == "mapped-site assembly exceeds expansion limit":
        return "assembly_capacity"
    if reason == "RESOURCE_LIMIT_REQUIRES_REVIEW":
        return "source_capacity"
    if isinstance(reason, str) and reason.startswith(("multiple residues at label_seq ",
                                                    "ValueError: multiple residues at label_seq ")):
        return "residue_ambiguity"
    return "source_or_readback"


def screen_issues(folder, result):
    reasons = result.get("reasons", ())
    if not isinstance(reasons, (dict, list)):
        return ["source_or_readback"]
    issues = set()
    for reason in reasons:
        if reason == "TECHNICAL_FAILURE":
            try:
                ev = read_screen_evidence(folder, result)
                errors = [item for entity in ev.get("entities") or []
                          for item in (entity, *entity.get("assembly_observations", []))
                          if item.get("status") == reason]
                if not errors or (isinstance(reasons, dict) and len(errors) != reasons[reason]):
                    issues.add("source_or_readback")
                for item in errors:
                    issues.add(classify_issue(item.get("reason") or item.get("error")))
            except (OSError, EOFError, zlib.error, ValueError, KeyError, TypeError, AttributeError):
                issues.add("source_or_readback")
        elif (reason in ("CANDIDATE_MAPPING_FETCH_FAILED", "MEASUREMENT_ERROR")
              and "ReadTimeout" in str(result.get("error", ""))
              and any(host in str(result["error"]) for host in ("www.ebi.ac.uk", "rest.uniprot.org"))):
            issues.add("metadata_timeout")
        else:
            issues.add(classify_issue(reason))
    return sorted(issues or {"source_or_readback"})


def annotated_site(site):
    """Preserve overlapping causes and exact candidates for the next bounded pass."""
    reasons = defaultdict(list)
    for pdb, labels in site.get("technical_classes", {}).items():
        for label in labels:
            reasons[label].append(pdb)
    held = site.get("projection_holds", {})
    for pdb, value in held.items():
        if value["all_unlocatable"]:
            reasons["projection_unlocatable"].append(pdb)
    info = {}
    if held:
        info["unlocatable_copies"] = sum(v["unlocatable_copies"] for v in held.values())
    if reasons:
        info["followup_candidates"] = {k: sorted(set(v)) for k, v in reasons.items()}
    return info
