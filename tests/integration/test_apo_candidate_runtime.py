"""Regression checks for the complete-site performance safeguards."""

import numpy as np
import pytest

import apo_c_complete_site as complete
import apo_c_site_guard as guard
import apo_c_use_decisions as decisions
from apo_batch_release import continuation_plan, site_continuations
from apo_c_pilot import read_json, sha, write_json
from apo_c_site_fetch import publish_pair
from apo_c_site_run import CompleteCandidateTimeout, site_path


def test_exact_neighbor_cache_is_local_to_one_copy_selection(monkeypatch):
    calls = []

    def measured(structure, model, points, radius, label, transform, **kwargs):
        calls.append((kwargs["selected_copies"], kwargs["probe_elements"], kwargs["index"]))
        return len(calls)

    monkeypatch.setattr(guard, "neighbors", measured)
    atom = np.array([[0.375, 1.0, 3.0]])
    index = object()
    transform = type("Operator", (), {"transform": object()})()
    original = guard.cached_candidate_neighbors(object(), 1, transform, ("copy A",),
                                                lambda: index, None)
    assert original(atom, ["C"]) == original(atom.copy(), ["C"]) == 1
    assert original(atom, ["N"]) == 2
    assert original(atom + 1e-12, ["C"]) == 3

    new_copy = guard.cached_candidate_neighbors(object(), 1, transform, ("copy B",),
                                                lambda: index, None)
    assert new_copy(atom, ["C"]) == 4
    assert [x[0] for x in calls] == [("copy A",)] * 3 + [("copy B",)]


def test_slow_candidate_writes_a_retryable_screen(tmp_path, monkeypatch):
    monkeypatch.setattr(complete, "complete_configuration_digest", lambda _: "frozen")
    system = "holo:1ABC:slow"
    args = (tmp_path, system, "2ABC", {"source": None, "revision": "1.0"}, {}, 32, 80)
    attempted = []

    def measure(*args, check_deadline):
        attempted.append(True)
        check_deadline()
        pytest.fail("a timed-out relationship cannot publish")

    monkeypatch.setattr(complete, "measure", measure)
    assert complete.measure_one(args, check_deadline=complete.candidate_deadline(0)) == "TECHNICAL"
    assert complete.measure_one(args, check_deadline=complete.candidate_deadline(20)) == "TECHNICAL"
    assert len(attempted) == 1
    receipt = read_json(site_path(tmp_path, system) / "screen" / "2ABC" / "screen.json")
    assert receipt["reason"] == CompleteCandidateTimeout.reason
    assert receipt["complete_attempt"] == 1


def test_timed_out_delivery_does_not_stop_next_candidate(tmp_path, monkeypatch):
    class Policy:
        def receipt(self, record):
            return record

    monkeypatch.setattr(decisions, "resolve_publication", lambda path: (path, Policy()))
    system = "holo:1ABC:delivery"
    site = site_path(tmp_path, system)
    for pdb in ("2ABC", "3ABC"):
        write_json(site / "screen" / pdb / "screen.json", {"status": "PASS"})

    def timed_out(*args):
        raise CompleteCandidateTimeout(CompleteCandidateTimeout.reason)

    assert publish_pair(tmp_path, system, "2ABC", timed_out) is None
    technical = read_json(site / "deliveries" / "2ABC.technical.json")
    assert technical["reason"] == CompleteCandidateTimeout.reason
    assert not (site / "deliveries" / "3ABC.technical.json").exists()

    def fast(*args):
        return {"records": [{}], "system_id": system, "pdb": "3ABC",
                "screen_sha256": sha(site / "screen" / "3ABC" / "screen.json")}

    assert publish_pair(tmp_path, system, "3ABC", fast)["records"]
    gaps = {"technical": {"2ABC": CompleteCandidateTimeout.reason}, "candidate_time_budget": ["2ABC"]}
    assert site_continuations({"status": "DISCOVERED"}, gaps) == ["candidate_time_budget"]
    plan = continuation_plan([{"system_id": system, "state": "QUALIFIED_COMPLETE",
                               "discovery": "DISCOVERED", "continuation": ["candidate_time_budget"],
                               "candidate_time_budget": ["2ABC"]}], "dispatch", "ledger")
    assert plan["tasks"][0]["timed_out_candidates"] == ["2ABC"]
    assert plan["tasks"][0]["preserve_released_first"]


def test_crystal_frame_readback_only_holds_the_affected_candidate(tmp_path, monkeypatch):
    class Policy:
        def receipt(self, record):
            return record

    monkeypatch.setattr(decisions, "resolve_publication", lambda path: (path, Policy()))
    system = "holo:1ABC:frame"
    site = site_path(tmp_path, system)
    for pdb in ("2ABC", "3ABC", "4ABC"):
        write_json(site / "screen" / pdb / "screen.json", {"status": "PASS"})
        write_json(site / "screen" / pdb / "evidence.json", {"candidate_source": {}})

    message = "Grids work only with the standard orientation of crystal frame (SCALEn)"
    frames = {"message": message}
    exec(compile("def build_neighbor_index():\n    raise RuntimeError(message)\n"
                 "def candidate_neighborhood():\n    return build_neighbor_index()\n",
                 "apo_c_site_guard.py", "exec"), frames)
    exec(compile("def real_site(*args):\n    return candidate_neighborhood()\n",
                 "verify_apo_c_coordinate_screen.py", "exec"), frames)

    assert publish_pair(tmp_path, system, "2ABC", frames["real_site"]) is None
    held = read_json(site / "deliveries" / "2ABC.rejected.json")
    assert held["reason"] == (
        "PHYSICAL_READBACK_SCOPE_UNRESOLVED: unsupported crystal frame orientation (SCALEn)"
    )
    assert held["screen_sha256"] == sha(site / "screen" / "2ABC" / "screen.json")
    assert not (site / "deliveries" / "2ABC.verified.json").exists()

    def fast(*args):
        return {"records": [{}], "system_id": system, "pdb": "3ABC",
                "screen_sha256": sha(site / "screen" / "3ABC" / "screen.json")}

    assert publish_pair(tmp_path, system, "3ABC", fast)["records"]

    def different_source(*args):
        raise RuntimeError(message)

    with pytest.raises(RuntimeError, match="standard orientation"):
        publish_pair(tmp_path, system, "4ABC", different_source)
    assert not (site / "deliveries" / "4ABC.rejected.json").exists()



@pytest.mark.parametrize("user_pause, expected", [(False, "screened_with_source_gaps"), (True, "paused")])
def test_complex_window_preserves_measurement_gaps_at_deadline(tmp_path, monkeypatch, user_pause, expected):
    import apo_c_complete_online as online

    system = "holo:1ABC:slow"
    write_json(tmp_path / "run.json", {"catalog": "fixture"})
    monkeypatch.setattr(online, "current_decisions", lambda *a, **k: type("Policy", (), {"binding": {}})())
    monkeypatch.setattr(online, "verify_holo_roster", lambda *a: [])
    monkeypatch.setattr(online, "verify_complete_inputs", lambda *_: None)
    monkeypatch.setattr(online, "interleaved_jobs", lambda *a: [None])
    monkeypatch.setattr(online, "live_index", lambda *_: {"sites": []})

    clock = [100.0]
    monkeypatch.setattr(online.time, "time", lambda: clock[0])

    def frozen(root, *args):
        write_json(root / "complete_inputs.json", {"candidate_snapshot": "fixed"})
        return {system: ["2ABC"]}, {}, {}, {}, {system: {}}

    def incomplete(root, *args, **kwargs):
        write_json(root / "source_delivery_cost.json", {"cumulative_gets": 0})
        if user_pause:
            write_json(root / "pause.request.json", {})
        else:
            clock[0] += 2
        return False

    monkeypatch.setattr(online, "freeze_complete_online", frozen)
    monkeypatch.setattr(online, "screen_as_ready", incomplete)
    online.complete_online(tmp_path, {"cache_before": 0, "wall_seconds": 1, "workers": 8,
                                     "fetch_workers": 4, "fetch_attempts": 1, "fetch_deadline": 1,
                                     "cache_runs": None, "network_revision_limit": 0}, resume=False)
    assert read_json(tmp_path / "online_status.json")["state"] == expected
    closeout = tmp_path / "complete_initial_closeout.json"
    if user_pause:
        assert not closeout.exists()
    else:
        assert read_json(closeout)["source_or_delivery_gaps"] == {system: {"2ABC": "SCREEN_NOT_COMMITTED"}}
