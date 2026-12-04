"""Query-state tests for bounded discovery, revision and sequence supplement."""
from concurrent.futures import ThreadPoolExecutor

import requests

import apo_c_complete_discovery as discovery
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
    q=technical_gaps({"technical":{"status":"QUERY_RETRY_PENDING","revision_gaps":{}}})
    assert inquiry_state(q)=="discovery_pending"
