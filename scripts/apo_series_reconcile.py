"""Resume an accepted Apo series using immutable evidence and one writer."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path

from apo_c_pilot import sha
from apo_c_site_run import writer_lock
from apo_supplemental_review import AdditionalReview, checked
from holo_archive_runtime import durable_json


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def segment_summary(root, number, expected, prior):
    series = root / "segments" / f"segment_{number:02d}"
    folder = root / "acceptance" / f"{number:02d}"
    accept = checked(folder / "accepted.json", expected)
    require(accept["state"] == "ACCEPTED" and accept["segment"] == number,
            "unaccepted or incorrect segment")
    basis = checked(folder / "review_basis.json", accept["basis"])
    require(basis["selection"] == accept["selection"] == sha(root / "selection.json"),
            "selection differs from acceptance")
    registration = checked(series / "registration.json", basis["registration"])
    permit = json.loads((series / "permit.json").read_bytes())
    require(permit["acceptance_sha"] == prior and permit["segment"] == number
            and permit["selection"] == basis["selection"]
            and permit["freeze"] == sha(series / "roster/freeze.json")
            and permit["code"] == sha(series / "production.py"), "broken predecessor or code binding")
    performance = checked(series / "performance.json", basis["performance"])
    end = checked(series / "compute_done.json", basis["seal"])
    review = checked(series / "audit_summary.json", basis["audit"])
    accounting = checked(series / "windows_accounting.json", performance["pins"]["windows_accounting.json"])
    sample = checked(series / "audit/sample.private.json", basis["sample"])
    require(sample["seed"] == registration["sample"]["seed"]
            and review["selection"] == basis["sample"], "audit sample changed")
    work = series / "actual"
    counts = Counter()
    rows = {}
    for name, pins in sample["pins"].items():
        part = Path(name).stem
        require(Path(name).name == name and name == part + ".json", "invalid window")
        window = work / part
        seal = checked(work / "queue" / name, pins[0])
        pointer = checked(window / "current_consumption.json", pins[1])
        view = Path(pointer["current_consumption_root"])
        require(view.resolve(strict=True) == view and view.parent == window,
                "wrong qualification directory")
        require(seal["state"] == "SEALED" and seal["pointer_sha256"] == pins[1]
                and pointer["review_sha256"] == pins[2] == sha(window / "mixed_independent_review.json")
                and sha(view / "site_outcomes.json") == pins[3]
                and sha(view / "qualified_index.json") == pins[4]
                and sha(view / "continuation_plan.json") == seal["continuation_plan_sha256"],
                "changed window evidence")
        archive = checked(work / "archives" / part / "complete.json", accounting[part]["archive_sha"])
        require(archive["state"] == "ARCHIVED_AND_REOPENED"
                and archive["pointer_sha256"] == pins[1], "archive unavailable")
        counts.update({key: seal[key] for key in ("sites", "pairs", "copies", "firsts")})
        rows[part] = pins
    require(counts["sites"] == registration["target"] and end["failed"] == 0
            and end["state"] == "ARCHIVED" and end["rc"] == 0
            and end["archive_count"] == end["windows"] == len(rows), "incomplete series")
    require(basis["total"] == performance["summary"] == accept["total"]
            and all(end[k] == v == accept["total"][k] for k, v in counts.items()),
            "window totals disagree")
    evidence = []
    for group in ("first", "extra", "zero", "peptide_first"):
        items = sample["groups"][group]
        require(len(items) == review["counts"][group], "audit count differs")
        if group != "peptide_first":
            require(len(items) == registration["sample"][group], "frozen sample count differs")
        require(len({item["system_id"] for item in items}) == len(items), "audit site repeated")
        for index, item in enumerate(items):
            key = f"{group}_{index:03d}"
            require(item["part"] in rows, "unregistered audit window")
            evidence.append([key, sha(series / "audit" / (key + ".private.json"))])
    require(hashlib.sha256(json.dumps(evidence).encode()).hexdigest() == basis["sample_hash"],
            "sample evidence changed")
    require(len(rows) == len(accounting) and set(accounting) == set(rows), "wrong window inventory")
    require(len([item for group in ("first", "peptide_first") for item in sample["groups"][group]
                 if item["type"] == "complex_peptide"]) == performance["groups"]["complex_peptide"]["firsts"],
            "missing peptide review")
    flagged = dict(basis["unresolved"])
    flagged.update(basis["needs_review"])
    if flagged:
        resolution = checked(folder / "resolution.json", accept["resolution"])
        require(resolution["review_basis"] == accept["basis"] and resolution["allow_continue"] is True,
                "unapproved review")
        decisions = dict(resolution.get("strict_hold", {}))
        decisions.update(resolution["findings"])
        require(set(flagged) == set(decisions), "incomplete resolution")
        for key, decision in decisions.items():
            require(decision["evidence_sha256"] and decision["reason"].strip(), "missing evidence")
            require(decision["outcome"] in {"supported", "limited_unresolved", "no_verified_miss",
                                            "isolated_and_revalidated", "repaired_and_revalidated"},
                    "unsupported disposition")
            if flagged[key] not in {"potential_miss", "independent_scope_needs_review",
                                    "nearby_partner_needs_review", "projection_disagreement",
                                    "missing_or_unstable_projection", "identity_needs_evidence",
                                    "required_chain_scope_review", "site_atoms_need_review"}:
                require(decision["outcome"] in {"isolated_and_revalidated", "repaired_and_revalidated"},
                        "unresolved failure")
            for name, digest in decision["evidence_sha256"].items():
                path = (folder / name).resolve(strict=True)
                require(path.is_relative_to(folder) and sha(path) == digest, "invalid evidence file")
        affected = {sample["groups"][key.rsplit("_", 1)[0]][int(key.rsplit("_", 1)[1])]["part"]
                    for key in flagged if not key.startswith("zero_")}
        for name in affected:
            AdditionalReview(work / name, expected).validate()
    require(sha(folder / "accepted.json") == expected, "late change to acceptance")
    return dict(segment=number, acceptance=expected, previous=prior, totals=dict(counts),
                findings=len(flagged), windows=len(rows))


def reconcile(root, destination, pinned, through):
    """Revalidate all signed predecessors. A partial or changed chain cannot advance."""
    root = root.resolve(strict=True)
    destination = destination.resolve()
    require(1 <= through < len(pinned), "range outside signed chain")
    with writer_lock(destination / ".writer.lock"):
        pilot = checked(root / "acceptance/00/accepted.json", pinned[0])
        require(pilot["state"] == "ACCEPTED" and pilot["segment"] == 0, "trial acceptance missing")
        for number in range(1, through + 1):
            result = segment_summary(root, number, pinned[number], pinned[number-1])
            target = destination / f"checked_{number:02d}.json"
            if target.exists():
                require(json.loads(target.read_bytes()) == result, "changed continuation record")
            else:
                durable_json(target, result)
        return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("series", type=Path)
    parser.add_argument("destination", type=Path)
    parser.add_argument("completion_sha256")
    parser.add_argument("--through", type=int)
    args = parser.parse_args()
    completion = checked(args.series / "complete.json", args.completion_sha256)
    chain = completion["receipts"]
    print(json.dumps(reconcile(args.series, args.destination, chain, args.through or len(chain)-1)))
