"""Evidence-bound supplemental review for an accepted rolling segment."""
import hashlib
import json
from pathlib import Path

from apo_c_pilot import sha


def checked(path, expected):
    content = path.read_bytes()
    if hashlib.sha256(content).hexdigest() != expected:
        raise ValueError(f"review input changed: {path.name}")
    return json.loads(content)


def target(record):
    identity = record["holo_identity"]
    return (record["system_id"], identity["source_sha256"], identity["revision"],
            identity["assembly"], tuple(identity["model_scope"]),
            tuple(sorted(map(tuple, identity["binding_instances"]))),
            tuple(sorted(map(tuple, identity["target_residue_instances"]))))


def candidate(record):
    source = record["apo_original"]
    return target(record), record["candidate"], source["sha256"], source["revision"]


def copy_key(record):
    return candidate(record), json.dumps(record["apo_observation"], sort_keys=True)


def entity(record):
    return (record.get("entity_identity_route") or {}).get("entity")


class AdditionalReview:
    """Load restrictions only from the current window's verified sample and signed findings."""

    def __init__(self, window, expected_acceptance):
        self.root = Path(window).resolve()
        segment = self.root.parent.parent
        if self.root.parent.name != "actual" or not segment.name.startswith("segment_"):
            raise ValueError("expected a production window")
        number = int(segment.name.removeprefix("segment_"))
        folder = segment.parent.parent / "acceptance" / f"{number:02d}"
        self.acceptance = folder / "accepted.json"
        self.digest = expected_acceptance
        accepted = checked(self.acceptance, self.digest)
        basis = checked(folder / "review_basis.json", accepted["basis"])
        if (accepted["state"] != "ACCEPTED" or accepted["segment"] != number
                or basis["segment"] != number or basis["selection"] != accepted["selection"]):
            raise ValueError("wrong segment acceptance")
        sample = checked(segment / "audit/sample.private.json", basis["sample"])
        pins = sample["pins"][self.root.name + ".json"]
        pointer = self.root / "current_consumption.json"
        info = checked(pointer, pins[1])
        view = Path(info["current_consumption_root"])
        if view.parent != self.root or view.resolve() != view:
            raise ValueError("wrong consumption view")
        self.pins = {pointer: pins[1], self.root / "mixed_independent_review.json": pins[2],
                     view / "qualified_index.json": pins[4], view / "use_decisions.json": info["policy"]["sha256"],
                     segment / "audit/sample.private.json": basis["sample"],
                     folder / "review_basis.json": accepted["basis"]}
        self.copies, self.entities, self.targets = set(), {}, set()
        triggers = dict(basis["unresolved"])
        triggers.update(basis["needs_review"])
        if triggers:
            self.pins[folder / "resolution.json"] = accepted["resolution"]
            review = checked(folder / "resolution.json", accepted["resolution"])
            decisions = dict(review.get("strict_hold", {}))
            decisions.update(review["findings"])
            if set(decisions) != set(triggers) or review["review_basis"] != accepted["basis"]:
                raise ValueError("incomplete review")
            for key, reason in triggers.items():
                group, index = key.rsplit("_", 1)
                item = sample["groups"][group][int(index)]
                if group == "zero" or item["part"] != self.root.name:
                    continue
                decision = decisions[key]
                if not decision.get("evidence_sha256"):
                    raise ValueError("unbound finding")
                for name, digest in decision["evidence_sha256"].items():
                    file = (folder / name).resolve(strict=True)
                    if not file.is_relative_to(folder) or sha(file) != digest:
                        raise ValueError("finding evidence changed")
                    self.pins[file] = digest
                if decision["outcome"] != "supported":
                    self.restrict(view, item, reason)
        self.validate()

    def restrict(self, view, item, reason):
        file = Path(item["receipt"])
        expected = view / "by_site" / item["system_id"].replace(":", "_") / "deliveries"
        if file.parent != expected or file.name != item["candidate"] + ".verified.json":
            raise ValueError("foreign review locator")
        raw = checked(file, item["pair_sha256"])
        self.pins[file] = item["pair_sha256"]
        record, = [v for v in raw["records"] if v["apo_observation"] == item["copy"]]
        if record["system_id"] != item["system_id"] or record["candidate"] != item["candidate"]:
            raise ValueError("wrong observation")
        if reason == "required_chain_scope_review":
            self.targets.add(target(record))
        elif reason == "identity_needs_evidence":
            self.entities.setdefault(candidate(record), set()).add(entity(record))
        else:
            self.copies.add(copy_key(record))

    def restricted(self, record):
        if target(record) in self.targets or copy_key(record) in self.copies:
            return True
        affected = self.entities.get(candidate(record))
        if not affected:
            return False
        return None in affected or entity(record) is None or entity(record) in affected

    def validate(self):
        if sha(self.acceptance) != self.digest or any(sha(p) != d for p, d in self.pins.items()):
            raise ValueError("stale additional review")
