"""Exercise the eligibility transitions that raw verified receipts cannot enforce."""
import hashlib
import json
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))

from apo_c_autopilot import coordinate_readback_candidate
from apo_c_component_routes import COFACTOR, CONFORMERS
from apo_c_site_guard import NEIGHBORHOOD_VERSION
from apo_c_use_decisions import UseDecisions, UsePolicyError, controlled_locator, current_decisions, current_index, holo_key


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


@pytest.mark.parametrize("scope, version, retained, status, reason", [
    ("OBSERVED_COMPETING_NEIGHBORHOOD", NEIGHBORHOOD_VERSION, False,
     "EXCLUDED", "OBSERVED_COMPETING_NEIGHBORHOOD"),
    ("OBSERVED_COMPETING_NEIGHBORHOOD", NEIGHBORHOOD_VERSION, True,
     "EXCLUDED", "OBSERVED_COMPETING_NEIGHBORHOOD"),
    ("OBSERVED_COMPETING_NEIGHBORHOOD", "obsolete", False,
     "HOLD_NEIGHBORHOOD", "RETAINED_COFACTOR_NOT_ESTABLISHED"),
    ("NO_COMPETING_NEIGHBORHOOD_OBSERVED", NEIGHBORHOOD_VERSION, False,
     "HOLD_NEIGHBORHOOD", "RETAINED_COFACTOR_NOT_ESTABLISHED"),
    ("NO_COMPETING_NEIGHBORHOOD_OBSERVED", NEIGHBORHOOD_VERSION, True, "ELIGIBLE", None),
])
def test_competing_neighborhood_takes_priority_over_unresolved_cofactor(scope, version, retained, status, reason):
    policy = UseDecisions(dict(schema_version=1, version="test-v1", decisions=[],
                               site_guards={"neighborhood": NEIGHBORHOOD_VERSION}), binding={})
    record = {
        "system_id": SID, "candidate": "9AAB", "readback_route": COFACTOR,
        "holo_identity": {"revision": "1.1", "source_sha256": "a" * 64, "assembly": "1",
                          "model_scope": [1], "target_residue_instances": [["1.C", "XYZ"]]},
        "apo_original": {"revision": "1.1", "sha256": "b" * 64},
        "apo_observation": {"assembly": "1", "model": 1, "instance": "1.A"},
    }
    audit = {
        "neighborhood_version": version, "target_projection": "MEASURED_NO_OVERLAP",
        "candidate_neighborhood": {"status": scope},
        "holo_neighborhood": {"status": "SINGLE_RECEPTOR_SCOPE_OBSERVED"},
        "retained_cofactor": {"fixture": True} if retained else None,
    }
    use = policy.record(record, audit)["empty_site_use"]
    assert (use["status"], use["reason"]) == (status, reason)
    assert use.get("retained_cofactor_status") == (None if retained else "NOT_ESTABLISHED")


def test_conformer_recheck_requires_its_own_complete_evidence_in_addition_to_neighborhood():
    route = {"decision": {"delivery_eligible": False}, "readback_route": CONFORMERS}
    assert coordinate_readback_candidate(route, include_routed=True)
    assert not coordinate_readback_candidate(route, include_routed=False)
    policy = UseDecisions(dict(schema_version=1, version="conformer-review", decisions=[],
                               site_guards={"neighborhood": NEIGHBORHOOD_VERSION}), binding={})
    record = dict(system_id=SID, candidate="9AAB", readback_route=CONFORMERS,
                  holo_identity={"revision": "1.1", "source_sha256": "a" * 64, "assembly": "1",
                                 "model_scope": [1], "target_residue_instances": [["1.C", "XYZ"]]},
                  apo_original={"revision": "1.1", "sha256": "b" * 64},
                  apo_observation={"assembly": "1", "model": 1, "instance": "1.A"})
    clear = {"status": "NO_COMPETING_NEIGHBORHOOD_OBSERVED"}
    audit = dict(neighborhood_version=NEIGHBORHOOD_VERSION, target_projection="MEASURED_NO_OVERLAP",
                 candidate_neighborhood=clear, holo_neighborhood={"status": "SINGLE_RECEPTOR_SCOPE_OBSERVED"})
    assert policy.record(record, audit)["empty_site_use"]["reason"] == "CANDIDATE_CONFORMERS_UNRESOLVED"
    assert policy.record(record, audit | {"complete_conformer_readback": clear})["empty_site_use"]["status"] == "ELIGIBLE"
    occupied = audit | {"complete_conformer_readback": clear,
                        "candidate_neighborhood": {"status": "OBSERVED_COMPETING_NEIGHBORHOOD"}}
    assert policy.record(record, occupied)["empty_site_use"]["status"] == "EXCLUDED"


def test_measured_polymer_overlap_withholds_only_affected_copies(tmp_path):
    policy_doc = dict(schema_version=1, version="crystal-review-test", decisions=[],
                      site_guards={"neighborhood": NEIGHBORHOOD_VERSION})
    digest = save(tmp_path / "use_decisions.json", policy_doc)
    save(tmp_path / "run.json", {"use_decisions": {"version": policy_doc["version"], "sha256": digest}})
    save(tmp_path / "discovery_outcomes.json", {SID: {}})
    identity = dict(revision="1.1", source_sha256="a" * 64, assembly="1",
                    model_scope=[1], target_residue_instances=[["1.C", "XYZ"]])
    records = [
        dict(system_id=SID, candidate="9AAB", holo_identity=identity,
             apo_original={"revision": "1.1", "sha256": "b" * 64},
             apo_observation={"assembly": "1", "model": 1, "instance": f"1.{chain}"})
        for chain in "ABCD"
    ]
    found = {"observed_competitor_atoms": 3, "probe_atoms_within_2A": 1, "probe_atoms_within_2_5A": 4}
    broad = {"polymer": True, "conformers": [found]}
    single = {"polymer": True, "conformers": [found | {"probe_atoms_within_2_5A": 1}]}
    alternate = {"polymer": True, "conformers": [found | {"probe_atoms_within_2A": 0}]}
    chemical = dict(broad, polymer=False)
    survey = {"status": "NO_COMPETING_NEIGHBORHOOD_OBSERVED"}
    audits = [
        {"neighborhood_version": NEIGHBORHOOD_VERSION, "target_projection": "MEASURED_NO_OVERLAP",
         "holo_neighborhood": {"status": "SINGLE_RECEPTOR_SCOPE_OBSERVED"}, "candidate_neighborhood": evidence}
        for evidence in (survey | {"groups": [broad]},
                         survey | {"groups": [single], "target_conformers": [{"groups": [single,alternate]}]},
                         survey | {"groups": [], "target_conformers": [{"groups": []}, {"groups": [broad]}]},
                         survey | {"groups": [chemical]})
    ]
    receipt = tmp_path / "by_site/holo_9AAA_sample/deliveries/9AAB.verified.json"
    receipt_sha = save(receipt, dict(system_id=SID, pdb="9AAB", verified_utc="2026-01-01T01:00:00+00:00",
                                     records=records, audits=audits))
    policy = current_decisions(tmp_path, required=True)
    row, = current_index(tmp_path, policy)["sites"]
    assert row["first"]["eligible_instances"] == [records[1]["apo_observation"], records[3]["apo_observation"]]
    assert [v["reason"] for v in row["withheld"]] == ["MEASURED_POLYMER_OVERLAP_REQUIRES_REVIEW"] * 2
    for record in (records[0], records[2]):
        locator = dict(system_id=SID, candidate="9AAB", pair_sha256=receipt_sha, copy=record["apo_observation"])
        with pytest.raises(ValueError, match="MEASURED_POLYMER_OVERLAP_REQUIRES_REVIEW"):
            controlled_locator(tmp_path, locator, policy)



def test_independent_use_follows_exact_receipt_and_current_curation(tmp_path):
    from apo_c_use_decisions import apo_key, controlled_record, live_index, verified_view

    root = tmp_path
    bind(root)
    save(root / "discovery_outcomes.json", {SID: {}})
    copy_a, copy_b = ({"assembly": "1", "model": 1, "instance": f"1.{chain}"} for chain in "AB")
    holo = {"revision": "1.1", "source_sha256": "a" * 64, "assembly": "1", "model_scope": [1],
            "target_residue_instances": [["1.C", "XYZ"]]}
    apo = {"revision": "1.1", "sha256": "b" * 64}
    pdb = "9AAB"
    records = [dict(system_id=SID, candidate=pdb, holo_identity=holo, apo_original=apo, apo_observation=copy)
               for copy in (copy_a, copy_b)]
    verified = root / "by_site/holo_9AAA_sample/deliveries/9AAB.verified.json"
    raw = {"system_id": SID, "pdb": pdb, "verified_utc": "2026-01-01T01:00:00+00:00",
           "records": records, "audits": [{"target_projection": "MEASURED_NO_OVERLAP"}] * 2}
    digest = save(verified, raw)
    a, b = (dict(system_id=SID, candidate=pdb, pair_sha256=digest, copy=copy) for copy in (copy_a,copy_b))
    assert live_index(root)["sites"][0]["qualified_copies"] == 2
    assert live_index(root, require_independent=True)["sites"][0]["qualified_copies"] == 0

    def curate(version, approvals, holds=()):
        view = root / f"current_consumption_v{version}"
        policy = {"schema_version": 1, "version": f"independent-{version}", "decisions": list(holds),
                  "independent_apo_qualification": {"version": f"review-{version}", "review_sha256": "e" * 64,
                                                     "observations": approvals}}
        binding = {"version": policy["version"], "sha256": save(view / "use_decisions.json", policy)}
        save(view/"run.json", {"use_decisions": binding})
        (view/"by_site").symlink_to(root/"by_site", target_is_directory=True)
        (view/"discovery_outcomes.json").symlink_to(root/"discovery_outcomes.json")
        save(root/"current_consumption.json", {"current_consumption_root": str(view), "policy": binding,
                                               "supersedes": [f"current_consumption_v{i}" for i in range(1,version)]})
        return view

    old = curate(1, [a])
    original = current_decisions(root, required=True)
    assert controlled_locator(root, a, original, require_independent=True)["independent_qualification"]["status"] == "APPROVED"
    with pytest.raises(ValueError, match="NO_EXACT_INDEPENDENT_APPROVAL"):
        controlled_locator(root, b, original, require_independent=True)
    assert [r["apo_observation"] for r in verified_view(root, SID, pdb, require_independent=True)["records"]] == [copy_a]
    assert live_index(root, require_independent=True)["sites"][0]["qualified_copies"] == 1

    hold = {"system_id": SID, "holo": holo_key(holo), "apo": apo_key(pdb, apo, copy_a),
            "status": "HOLD_INDEPENDENT_REVIEW", "use": "EMPTY_SITE_APO", "reason": "review pending",
            "effective_utc": "2026-01-01T00:00:00+00:00", "evidence": {"method": "review"}}
    curate(2, [a, b], [hold])
    assert live_index(old, require_independent=True)["sites"][0]["first"]["eligible_instances"] == [copy_b]
    with pytest.raises(ValueError, match="HOLD_INDEPENDENT_REVIEW"):
        controlled_record(verified, copy_a, original, require_independent=True)
    assert controlled_record(verified, copy_b, original, require_independent=True)["independent_qualification"]["evidence_version"] == "review-2"

    new_hash = save(verified, raw | {"verified_utc": "2026-01-01T02:00:00+00:00"})
    assert live_index(old, require_independent=True)["sites"][0]["first"] is None
    with pytest.raises(ValueError, match="NO_EXACT_INDEPENDENT_APPROVAL"):
        controlled_locator(root, b | {"pair_sha256": new_hash}, original, require_independent=True)
