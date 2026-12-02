"""Exercise the eligibility transitions that raw verified receipts cannot enforce."""
import hashlib
import json
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))

from apo_c_use_decisions import UsePolicyError, controlled_locator, current_decisions, current_index, holo_key


SID = "holo:9AAA:sample"


def save(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value), encoding="utf-8")
    return hashlib.sha256(path.read_bytes()).hexdigest()


def bind(root, version="test-v1", rules=()):
    sha = save(root / "use_decisions.json", dict(schema_version=1, version=version, decisions=list(rules)))
    binding = {"version": version, "sha256": sha}
    save(root / "run.json", {"use_decisions": binding})
    return binding


@pytest.mark.parametrize("fault,reason", [
    ("missing_file", "USE_POLICY_MISSING"),
    ("missing_registration", "USE_POLICY_UNREGISTERED"),
    ("wrong_hash", "USE_POLICY_HASH_MISMATCH"),
    ("wrong_version", "USE_POLICY_VERSION_MISMATCH"),
])
def test_pinned_run_can_resume_only_after_correct_policy_returns(tmp_path, fault, reason):
    binding = bind(tmp_path)
    source = tmp_path / "use_decisions.json"
    config = tmp_path / "run.json"
    content = source.read_bytes()
    save(tmp_path / "online_policy.json", {"use_decisions": binding})
    if fault == "missing_file":
        source.unlink()
    elif fault == "missing_registration":
        config.unlink()
    else:
        document = dict(schema_version=1, version="old", decisions=[])
        sha = save(source, document)
        if fault == "wrong_version":
            wrong = dict(binding, sha256=sha)
            save(config, {"use_decisions": wrong})
            save(tmp_path / "online_policy.json", {"use_decisions": wrong})
    with pytest.raises(UsePolicyError, match=reason) as error:
        current_decisions(tmp_path)
    assert error.value.as_receipt()["status"] == "RETRYABLE_TECHNICAL"
    source.write_bytes(content)
    save(config, {"use_decisions": binding})
    save(tmp_path / "online_policy.json", {"use_decisions": binding})
    assert current_decisions(tmp_path).binding == binding


def test_retained_locator_and_index_apply_the_same_copy_specific_use(tmp_path):
    identity = {"revision": "1.1", "source_sha256": "a" * 64, "assembly": "1", "model_scope": [1],
                "target_residue_instances": [["1.C", "XYZ"]]}
    records = [
        {"system_id": SID, "candidate": "9AAB", "holo_identity": identity,
         "apo_original": {"revision": "1.1", "sha256": "b" * 64},
         "apo_observation": {"assembly": "1", "model": 1, "instance": f"1.{chain}"}}
        for chain in "ABC"
    ]
    rule = dict(system_id=SID, use="EMPTY_SITE_APO", status="EXCLUDED", reason="REFERENCE_OCCUPIED",
                effective_utc="2026-01-01T00:00:00+00:00", holo=holo_key(identity),
                apo=dict(pdb="9AAB", **records[1]["apo_original"], **records[1]["apo_observation"]))
    bind(tmp_path, rules=[rule])
    save(tmp_path / "discovery_outcomes.json", {SID: {}})
    receipt = tmp_path / "by_site/holo_9AAA_sample/deliveries/9AAB.verified.json"
    sha = save(receipt, dict(system_id=SID, pdb="9AAB", verified_utc="2026-01-01T01:00:00+00:00",
                             records=records, audits=[{"local_ca_rmsd_independent_A": None},
                                                      {"local_ca_rmsd_independent_A": 0.2},
                                                      {"target_projection": "MEASURED_NO_OVERLAP"}]))
    policy = current_decisions(tmp_path, required=True)
    row, = current_index(tmp_path, policy)["sites"]
    assert row["first"]["eligible_instances"] == [records[2]["apo_observation"]]
    assert row["qualified_copies"] == 1
    assert [v["status"] for v in row["withheld"]] == ["HOLD_TARGET_PROJECTION", "EXCLUDED"]
    locator = dict(system_id=SID, candidate="9AAB", pair_sha256=sha)
    for record, status in zip(records[:2], ("HOLD_TARGET_PROJECTION", "EXCLUDED")):
        with pytest.raises(ValueError, match=status):
            controlled_locator(tmp_path, dict(locator, copy=record["apo_observation"]), policy)
    assert controlled_locator(tmp_path, dict(locator, copy=records[2]["apo_observation"]), policy)[
        "empty_site_use"]["status"] == "ELIGIBLE"
