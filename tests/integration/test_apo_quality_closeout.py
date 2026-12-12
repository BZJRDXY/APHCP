from pathlib import Path
from types import SimpleNamespace

import pytest

from apo_batch_release import continuation_plan, site_continuations
from apo_review_revision import build_reviewers, structure_revision
from apo_screen_holds import annotated_site, classify_issue, projection_hold, screen_issues
from apo_window_outcomes import followup


def version(major, minor, content="Structure model"):
    return dict(data_content_type=content, major_revision=major, minor_revision=minor)


def test_review_model_history_including_map_and_malformed_versions(tmp_path):
    series = [version("1", "10"), version("1", "9"), version("2", "1", "EM metadata")]
    assert structure_revision(series) == structure_revision(reversed(series)) == "1.10"
    assert structure_revision(series + [version(2, 0)]) == "2.0"
    assert structure_revision([series[-1]]) is None
    for bad in ("", "-1", "1.5", "?", None, False):
        assert structure_revision(series + [version(2, bad)]) is None
    with pytest.raises(ValueError, match="unrecognized"):
        build_reviewers(Path(__file__), Path(__file__), tmp_path / "output")
    assert not (tmp_path / "output").exists()


def test_mixed_sites_keep_each_hold_and_first():
    row = dict(technical={"A": [], "B": [], "C": [], "D": []},
               technical_classes={"A": ["assembly_capacity"], "B": ["source_capacity"],
                                  "C": ["residue_ambiguity"], "D": ["metadata_timeout"]},
               projection_holds={"E": dict(unlocatable_copies=2, all_unlocatable=True),
                                 "F": dict(unlocatable_copies=1, all_unlocatable=False)})
    labels = site_continuations({"status": "HAS_CANDIDATES", "budget_omitted": 1}, row)
    entry = dict(system_id="test", state="QUALIFIED_COMPLETE", discovery="HAS_CANDIDATES",
                 continuation=labels, **annotated_site(row))
    task, = continuation_plan([entry], "dispatch", "ledger")["tasks"]
    assert task["preserve_released_first"]
    assert set(task["actions"]) == {"review_target_projection", "review_assembly_capacity",
                                   "review_source_capacity", "recover_metadata_response",
                                   "review_residue_identity", "continue_candidate_budget"}
    assert task["followup_candidates"]["projection_unlocatable"] == ["E"]
    assert entry["unlocatable_copies"] == 3
    assert followup(entry) == "technical"
    assert followup(dict(entry, continuation=["assembly_capacity"])) == "resource_review"
    assert followup(dict(entry, continuation=["projection_unlocatable"])) == "projection_review"
    assert site_continuations({"status": "ok"}, dict(technical={"legacy": []})) == ["source_or_readback"]


def test_screen_limits_keep_unexplained_errors_and_data(tmp_path, monkeypatch):
    def evidence(*_):
        return {"entities": [{"assembly_observations": [
            dict(status="TECHNICAL_FAILURE", reason="mapped-site assembly exceeds expansion limit"),
            dict(status="TECHNICAL_FAILURE", error="ValueError: multiple residues at label_seq 7")]}]}

    desc = dict(status="TECHNICAL", reasons={"TECHNICAL_FAILURE": 2})
    assert screen_issues(tmp_path, desc) == ["source_or_readback"]
    monkeypatch.setattr("apo_screen_holds.read_screen_evidence", evidence)
    assert screen_issues(tmp_path, desc) == ["assembly_capacity", "residue_ambiguity"]
    desc["reasons"]["TECHNICAL_FAILURE"] = 3
    assert "source_or_readback" in screen_issues(tmp_path, desc)
    assert screen_issues(tmp_path, dict(reasons=["MEASUREMENT_ERROR"],
                                        error="ReadTimeout at rest.uniprot.org")) == ["metadata_timeout"]
    assert screen_issues(tmp_path, dict(reasons=["MEASUREMENT_ERROR"])) == ["source_or_readback"]


def test_partial_projection_hold_never_hides_eligible_copy():
    def screen(row, identity):
        return dict(use_observations=[dict(geometry={"pocket_ca_count": 2},
                                           empty_site_use=dict(status=status)) for status in row["copies"]])

    raw = dict(status="PASS", copies=["HOLD_TARGET_PROJECTION", "ELIGIBLE"])
    assert projection_hold(raw, SimpleNamespace(screen=screen), {}) == dict(
        mapped_ca_counts=[2], unlocatable_copies=1, all_unlocatable=False)
    assert raw["copies"][-1] == "ELIGIBLE"


def test_ambiguous_positions_and_timeouts_have_distinct_tasks():
    by_site = {"technical": {"1ABC": "multiple residues at label_seq 203",
                             "2ABC": "COMPLETE_CANDIDATE_TIME_BUDGET"},
               "candidate_time_budget": ["2ABC"]}
    by_site["technical_classes"] = {"1ABC": [classify_issue(by_site["technical"]["1ABC"])]}
    assert site_continuations({"status": "ok"}, by_site) == ["candidate_time_budget", "residue_ambiguity"]
    assert annotated_site(by_site)["followup_candidates"] == {"residue_ambiguity": ["1ABC"]}
    assert classify_issue("PINNED_ORIGINAL_UNAVAILABLE") == "source_or_readback"
