"""Query-state tests for bounded discovery, revision and sequence supplement."""
from concurrent.futures import ThreadPoolExecutor
from types import SimpleNamespace

import requests
import pytest

import apo_c_complete_discovery as discovery
import apo_c_complete_online as online
from apo_c_complete_site import complete_configuration_digest
from apo_c_complete_online import inquiry_state, supplement_plan, technical_gaps
from apo_c_pilot import read_json, sha
from holo_archive_runtime import durable_json


SID="holo:9AAA:case"


def test_unavailable_query_is_retryable_and_valid_empty_is_immutable(tmp_path,monkeypatch):
    calls=[]
    def query(*args,**kwargs):
        calls.append(1)
        if len(calls)<=2:
            raise requests.ConnectionError("fixture outage")
        return {"status":"ZERO_JOINT_CANDIDATES","entities":{},"candidate_order":[]}
    monkeypatch.setattr(discovery,"discover_complete",query)
    assert discovery.discover_site(tmp_path,"initial",SID,lambda:False)[1]["status"]=="QUERY_RETRY_PENDING"
    assert discovery.discover_site(tmp_path,"initial",SID,lambda:False)[1]["status"]=="ZERO_JOINT_CANDIDATES"
    assert discovery.discover_site(tmp_path,"initial",SID,lambda:False)[1]["status"]=="ZERO_JOINT_CANDIDATES"
    assert len(calls)==3


def test_finite_query_exhaustion_has_no_further_requests(tmp_path,monkeypatch):
    calls=[]
    def down(*args,**kwargs):
        calls.append(1)
        raise requests.ConnectionError("unavailable")
    monkeypatch.setattr(discovery,"discover_complete",down)
    assert discovery.discover_site(tmp_path,"initial",SID,lambda:False)[1]["status"]=="QUERY_RETRY_PENDING"
    for _ in range(2):
        error=discovery.discover_site(tmp_path,"initial",SID,lambda:False)[1]
        assert error["status"]=="QUERY_RETRY_BUDGET_EXHAUSTED"
    assert len(calls)==4


def test_partial_revision_registers_good_sibling_and_only_retries_missing(tmp_path,monkeypatch):
    calls=[]
    def lookup(root,entries,token):
        calls.append(tuple(entries))
        if len(calls)<=2:
            return ({"9AAA":{"revision":"1"}} if "9AAA" in entries else {}),{"tag":token}
        return {"9AAB":{"revision":"1"}},{"tag":token}
    monkeypatch.setattr(discovery,"entry_metadata",lookup)
    wanted={"9AAA","9AAB"}
    with ThreadPoolExecutor(max_workers=2) as pool:
        rows,gaps=discovery.revision_records(tmp_path,wanted,lambda:False,pool)
        assert rows["9AAA"]["metadata"]=={"revision":"1"} and gaps=={"9AAB":"REVISION_RETRY_PENDING"}
        first=rows["9AAA"]
        final,gaps=discovery.revision_records(tmp_path,wanted,lambda:False,pool)
        assert final["9AAA"]==first and set(final)==wanted and not gaps
    assert calls==[("9AAA","9AAB"),("9AAB",),("9AAB",)]


def test_snapshot_advance_preserves_old_pair_registrar_and_snapshot(tmp_path):
    registration=tmp_path/"online_policy.json"
    durable_json(registration,{"permanent":"fixture"})
    cfg={"catalog":"x","max_assignments":32,"max_assemblies":80,"holo_input_sha256":{},"code":{}}
    base={n:{} for n in discovery.SNAPSHOT_FILES if n!="complete_inputs.json"}
    before=discovery.publish_snapshot(tmp_path,cfg,base)
    after=discovery.publish_snapshot(tmp_path,cfg,base|{"complete_pairs.json":{SID:["9AAB"]}})
    assert before!=after and read_json(tmp_path/"complete_pairs.json")=={SID:["9AAB"]}
    assert read_json(tmp_path/"complete_freezes"/before/"complete_pairs.json")=={}
    assert complete_configuration_digest(tmp_path)==sha(registration)


def test_supplement_excludes_nonzero_technical_and_budget_cutoff(tmp_path):
    base={"index":{"sites":[{"system_id":s,"first":({"pdb":"9AAA"} if s=="first" else None)}
                             for s in ("first","empty","missing","technical","cutoff")]},
          "initial_outcomes":{s:{"budget_omitted":1 if s=="cutoff" else 0}
                              for s in ("first","empty","missing","technical","cutoff")},
          "source_or_delivery_gaps":{"missing":{"9AAB":"TECHNICAL"}},
          "query_gaps":{"technical":["retry pending"]}}
    durable_json(tmp_path/"complete_initial_closeout.json",base)
    plan=supplement_plan(tmp_path,base,{"supplement_candidate_limit":16})
    assert {s for s,row in plan["sites"].items() if row["maximum_new_candidates"]}=={"empty"}
    for s in ("first", "missing", "empty"):
        base["initial_outcomes"][s]["sparse_homomer_supplement_deferred"] = s != "empty"
    scoped = supplement_plan(tmp_path, base, {"supplement_candidate_limit": 8, "defer_sparse_homomer": True})
    assert not any(row["maximum_new_candidates"] for row in scoped["sites"].values())
    base["initial_outcomes"]["empty"]["sparse_homomer_supplement_deferred"] = True
    scoped = supplement_plan(tmp_path, base, {"supplement_candidate_limit": 8, "defer_sparse_homomer": True})
    assert scoped["sites"]["empty"]["maximum_new_candidates"] == 8
    q=technical_gaps({"technical":{"status":"QUERY_RETRY_PENDING","revision_gaps":{}}})
    assert inquiry_state(q)=="discovery_pending"


def test_complete_online_reuses_registered_shared_fetch_pool(tmp_path, monkeypatch):
    pool = tmp_path / "coordinate-pool"
    binding = {"version": "fixture", "sha256": "test"}
    calls = []
    durable_json(tmp_path / "run.json", {"catalog": "fixture"})

    def freeze(root, options, stop, roster, supplements):
        durable_json(root / "complete_inputs.json", {
            "online_policy_sha256": sha(root / "online_policy.json"),
            "candidate_snapshot": "fixture",
        })
        return {}, {}, {}, {}, {}

    def screen(root, jobs, *args, shared_fetch_root, **kwargs):
        calls.append(shared_fetch_root)
        assert kwargs["complete"]
        durable_json(root / "source_delivery_cost.json", {})
        return True

    monkeypatch.setattr(online, "current_decisions", lambda *a, **k: SimpleNamespace(binding=binding))
    monkeypatch.setattr(online, "verify_holo_roster", lambda *a: {})
    monkeypatch.setattr(online, "freeze_complete_online", freeze)
    monkeypatch.setattr(online, "verify_complete_inputs", lambda root: None)
    monkeypatch.setattr(online, "screen_as_ready", screen)
    monkeypatch.setattr(online, "live_index", lambda root: {"sites": []})
    options = dict(workers=1, fetch_workers=4, fetch_attempts=2, fetch_deadline=90,
                   cache_runs=None, cache_before=0, network_revision_limit=12,
                   wall_seconds=120, shared_fetch_root=str(pool))

    online.complete_online(tmp_path, options, resume=False)
    online.complete_online(tmp_path, {}, resume=True)

    assert read_json(tmp_path / "online_policy.json")["options"]["shared_fetch_root"] == str(pool)
    assert calls == [pool, pool]


@pytest.mark.parametrize("operator_pause,expected", [
    (False, "screened_with_supplement_continuation"),
    (True, "paused"),
])
def test_optional_query_gap_keeps_primary_usable_but_respects_pause(tmp_path, monkeypatch,
                                                            operator_pause, expected):
    binding = {"version": "fixture", "sha256": "test"}
    durable_json(tmp_path / "run.json", {"catalog": "fixture", "complete_defer_sparse_homomer": True})
    phase = []

    def freeze(root, options, stop, roster, supplements):
        phase.append(bool(supplements))
        durable_json(root / "complete_inputs.json", {
            "online_policy_sha256": sha(root / "online_policy.json"),
            "candidate_snapshot": "fixture",
        })
        outcome = {"status": "HAS_JOINT_CANDIDATES", "budget_omitted": 0,
                   "sparse_homomer_supplement_deferred": True}
        if supplements:
            outcome["supplement"] = {"status": "QUERY_RETRY_PENDING"}
        return {SID: []}, {}, {}, {}, {SID: outcome}

    def screen(root, *args, **kwargs):
        durable_json(root / "source_delivery_cost.json", {})
        if phase[-1] and operator_pause:
            durable_json(root / "pause.request.json", {})
            return False
        return True

    monkeypatch.setattr(online, "current_decisions", lambda *a, **k: SimpleNamespace(binding=binding))
    monkeypatch.setattr(online, "verify_holo_roster", lambda *a: {SID: {}})
    monkeypatch.setattr(online, "freeze_complete_online", freeze)
    monkeypatch.setattr(online, "verify_complete_inputs", lambda root: None)
    monkeypatch.setattr(online, "screen_as_ready", screen)
    monkeypatch.setattr(online, "live_index", lambda root: {"sites": [{"system_id": SID, "first": None}]})
    options = dict(workers=1, fetch_workers=4, fetch_attempts=2, fetch_deadline=90,
                   cache_runs=None, cache_before=0, network_revision_limit=12,
                   wall_seconds=120, supplement_candidate_limit=8)
    online.complete_online(tmp_path, options, resume=False)
    initial = sha(tmp_path / "complete_initial_closeout.json")
    online.complete_online(tmp_path, {}, resume=True)
    assert phase == [False, True]
    assert read_json(tmp_path / "online_status.json")["state"] == expected
    assert sha(tmp_path / "complete_initial_closeout.json") == initial
    assert (tmp_path / "complete_supplement_closeout.json").is_file() is not operator_pause
