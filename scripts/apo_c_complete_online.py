"""Execute registered whole-site discovery, screening and bounded sequence supplementation."""
from contextlib import contextmanager
from pathlib import Path
from urllib.parse import urlsplit
import json
import os
import time

import requests

from apo_c_complete_discovery import INPUT_FILES, SNAPSHOT_FILES, freeze_complete_online, verify_holo_roster
from apo_c_complete_site import verify_complete_inputs
from apo_c_pilot import now, read_json, sha
from apo_c_site_fetch import screen_as_ready
from apo_c_site_run import active_dispatch_time, complete_stop_epoch, site_path
from apo_c_use_decisions import current_decisions, live_index
from holo_archive_runtime import durable_json


@contextmanager
def log_metadata_traffic(root):
    from apo_c_worker_budget import metadata_lease

    send=requests.Session.send
    ledger=root/"complete_http_transactions.jsonl"
    def wrapped(session,request,**kwargs):
        target=urlsplit(request.url)
        start=time.monotonic()
        row={"endpoint":target.netloc+target.path,"started_utc":now(),"bytes":0}
        request_started = None
        try:
            with metadata_lease():
                request_started = time.monotonic()
                response=send(session,request,**kwargs)
        except requests.RequestException as error:
            row["status"]=type(error).__name__
            raise
        else:
            row.update(status=response.status_code,bytes=len(response.content))
            return response
        finally:
            finished = time.monotonic()
            row["elapsed_s"] = round(finished - start, 4)
            if request_started is not None:
                row["metadata_slot_wait_s"] = round(request_started - start, 4)
                row["response_s"] = round(finished - request_started, 4)
            encoded=(json.dumps(row,sort_keys=True)+"\n").encode()
            with ledger.open("ab",buffering=0) as out:
                out.write(encoded)
    requests.Session.send=wrapped
    try:
        yield
    finally:
        requests.Session.send=send


def metadata_cost(root):
    path=root/"complete_http_transactions.jsonl"
    rows=[json.loads(line) for line in path.read_bytes().splitlines() if line] if path.is_file() else []
    return {"metadata_http_calls":len(rows),"metadata_http_bytes":sum(row["bytes"] for row in rows)}


def technical_gaps(outcomes):
    details={}
    for sid,d in outcomes.items():
        gaps=[]
        for phase,row in (("initial",d),("supplement",d.get("supplement",{}))):
            if row.get("status") in ("QUERY_RETRY_PENDING","QUERY_RETRY_BUDGET_EXHAUSTED"):
                gaps.append({"phase":phase,"query":row["status"]})
            if row.get("revision_gaps"):
                gaps.append({"phase":phase,"revisions":row["revision_gaps"]})
        if gaps:
            details[sid]=gaps
    return details


def inquiry_state(gaps):
    if any("QUERY_RETRY_PENDING"==item.get("query") or "REVISION_RETRY_PENDING" in item.get("revisions",{}).values()
           for rows in gaps.values() for item in rows):
        return "discovery_pending"
    return "screened_with_discovery_gaps" if gaps else None


def source_and_delivery_gaps(root,pairs):
    report={}
    for sid,entries in pairs.items():
        issues={}
        for pdb in entries:
            p=site_path(root,sid)
            result=p/"screen"/pdb/"screen.json"
            if not result.is_file():
                issues[pdb]="SCREEN_NOT_COMMITTED"
            elif (p/"deliveries"/(pdb+".technical.json")).is_file():
                issues[pdb]="DELIVERY_TECHNICAL"
            else:
                row=read_json(result)
                if row["status"]=="TECHNICAL":
                    issues[pdb]={"reason":row.get("reason"),"source":row.get("source_signature",{})}
        if issues:
            report[sid]=issues
    return report


def supplement_plan(root,baseline,cfg):
    plans={}
    for row in baseline["index"]["sites"]:
        sid=row["system_id"]
        evidence=baseline["initial_outcomes"][sid]
        if row["first"]:
            why="INITIAL_QUALIFIED_FIRST"
        elif (cfg.get("defer_sparse_homomer", False)
                and not evidence.get("sparse_homomer_supplement_deferred")):
            why="INITIAL_OUTSIDE_SPARSE_HOMOMER_SCOPE"
        elif sid in baseline["query_gaps"]:
            why="INITIAL_QUERY_OR_REVISION_UNRESOLVED"
        elif sid in baseline["source_or_delivery_gaps"]:
            why="INITIAL_SOURCE_OR_SCREEN_UNRESOLVED"
        elif evidence["budget_omitted"]:
            why="INITIAL_CANDIDATE_BUDGET_TRUNCATED"
        else:
            why="ELIGIBLE_ZERO_FIRST"
        plans[sid]={"decision":why,"maximum_new_candidates":cfg["supplement_candidate_limit"] if why=="ELIGIBLE_ZERO_FIRST" else 0}
    return {"baseline_sha256":sha(root/"complete_initial_closeout.json"),"sites":plans}


def interleaved_jobs(root,pairs,routes,pins,metadata):
    for i in range(max(map(len,pairs.values()),default=0)):
        for sid,row in pairs.items():
            if i<len(row):
                pdb=row[i]
                yield root,sid,pdb,routes[sid]["entities"][pdb],pins[pdb],metadata[pdb],False


def complete_online(root, options, *, resume):
    settings=root/"online_policy.json"
    pause=root/"pause.request.json"
    frozen_policy=current_decisions(root,required=True).binding
    if settings.is_file():
        registered=read_json(settings)
        if not resume:
            raise ValueError("complete-site Run is already registered; use --resume")
        options=registered["options"]
        if not options.get("complete") or not options.get("incremental_query"):
            raise ValueError("this Run uses an older frozen online contract; use its original code")
        if registered["use_decisions"]!=frozen_policy:
            raise ValueError("online registration and frozen measurement policy differ")
    else:
        if resume:
            raise ValueError("complete-site Run has no frozen online registration")
        if any(os.path.lexists(root/n) for n in SNAPSHOT_FILES):
            raise ValueError("online complete-site registration requires only Holo inputs")
        code=Path(__file__).parent
        options=options|{"complete":True,"incremental_query":True,
            "catalog":read_json(root/"run.json")["catalog"],"max_assignments":32,"max_assemblies":80,"cache_before":
                options["cache_before"] if options["cache_before"] is not None else time.time(),
            "holo_input_sha256":{n:sha(root/n) for n in INPUT_FILES if (root/n).is_file()},
            "code":{p.name:sha(p) for p in sorted(code.glob("*.py"))}}
        if read_json(root/"run.json").get("complete_defer_sparse_homomer", False):
            options["defer_sparse_homomer"] = True
        registered=dict(options=options,started_utc=now(),stop_epoch=time.time()+options["wall_seconds"],
                        use_decisions=frozen_policy)
        durable_json(settings,registered)
    for name,checksum in options["code"].items():
        if sha(Path(__file__).with_name(name))!=checksum:
            raise ValueError(f"online code changed: {name}")
    for name,checksum in options["holo_input_sha256"].items():
        if sha(root/name)!=checksum:
            raise ValueError(f"registered Holo inputs changed: {name}")
    if (root/"complete_inputs.json").is_file():
        verify_complete_inputs(root)
        if read_json(root/"complete_inputs.json")["online_policy_sha256"]!=sha(settings):
            raise ValueError("online policy changed since candidate freeze")
    duration = options["wall_seconds"]
    original_start = registered["stop_epoch"] - duration
    with active_dispatch_time(settings, duration, original_start, time):
        live = dict(registered, stop_epoch=complete_stop_epoch(root, registered))
        return _screen_registered(root, options, live, pause, resume)


def _screen_registered(root, options, registered, pause, resume):
    roster=verify_holo_roster(root,options)
    if resume:
        pause.unlink(missing_ok=True)
    def stop():
        return pause.exists() or time.time()>=registered["stop_epoch"]
    def checkpoint(state,n,**detail):
        durable_json(root/"online_status.json",dict(state=state,candidate_relations=n,
            started_utc=registered["started_utc"],updated_utc=now(),mode="complete_sites",**detail))

    baseline=root/"complete_initial_closeout.json"
    plan_path=root/"complete_supplement_plan.json"
    supplements=[]
    if baseline.is_file() and options.get("supplement_candidate_limit",0)>0:
        plan=supplement_plan(root,read_json(baseline),options)
        if plan_path.is_file():
            if read_json(plan_path)!=plan:
                raise ValueError("supplement plan differs from the frozen initial closeout")
        else:
            durable_json(plan_path,plan)
        supplements=[sid for sid,x in plan["sites"].items() if x["maximum_new_candidates"]]
    phase="supplement" if plan_path.is_file() else "initial"
    n=0
    try:
        checkpoint("running",n,phase=phase)
        with log_metadata_traffic(root):
            pairs, metadata, pins, routes, outcomes=freeze_complete_online(root,options,stop,roster,supplements)
        verify_complete_inputs(root)
        jobs=list(interleaved_jobs(root,pairs,routes,pins,metadata))
        n=len(jobs)
        gaps=technical_gaps(outcomes)
        checkpoint("running",n,phase=phase,query_and_revision_gaps=gaps)
        shared_fetch = options.get("shared_fetch_root")
        finished=screen_as_ready(root,jobs,options["workers"],options["fetch_workers"],options["fetch_attempts"],
             options["fetch_deadline"],Path(options["cache_runs"]) if options["cache_runs"] else None,
             options["cache_before"],catalog=options["catalog"],pause=stop,started_utc=registered["started_utc"],
             complete=True,network_revision_limit=options["network_revision_limit"],
             shared_fetch_root=Path(shared_fetch) if shared_fetch else None,
             async_delivery=options.get("async_delivery", False),
             release_retry_slot=options.get("release_retry_slot", False))
        index=live_index(root)
        durable_json(root/"controlled_use_index.json",index)
        source_gaps=source_and_delivery_gaps(root,pairs)
        search_state=inquiry_state(gaps)
        state=search_state or ("screened_with_source_gaps" if source_gaps else "screened")
        optional_pause = (phase=="supplement" and options.get("defer_sparse_homomer")
                          and not pause.exists() and (not finished or search_state=="discovery_pending"
                                                      or time.time()>=registered["stop_epoch"]))
        if optional_pause:
            # A bounded optional search cannot withhold an otherwise sealed primary inventory.
            state="screened_with_supplement_continuation"
        at_deadline = time.time() >= registered["stop_epoch"]
        if not optional_pause and (not finished or stop()):
            if pause.exists():
                state = "paused"
            elif at_deadline and (root / "complete_inputs.json").is_file():
                # The candidate view is frozen. Unfinished relationships remain
                # technical gaps in the ledger, and completed copies can publish.
                state = "screened_with_source_gaps"
            else:
                state = "paused"
        if (state.startswith("screened") and phase=="initial"
                and search_state!="discovery_pending" and not baseline.is_file()):
            durable_json(baseline,dict(frozen_utc=now(),index=index,initial_outcomes=outcomes,query_gaps=gaps,
                source_or_delivery_gaps=source_gaps,candidate_snapshot=read_json(root/"complete_inputs.json")["candidate_snapshot"],
                coordinate_cost=read_json(root/"source_delivery_cost.json"),**metadata_cost(root)))
        elif state.startswith("screened") and phase=="supplement":
            durable_json(root/"complete_supplement_closeout.json",dict(updated_utc=now(),index=index,query_gaps=gaps,
                source_or_delivery_gaps=source_gaps,coordinate_cost=read_json(root/"source_delivery_cost.json"),
                candidate_snapshot=read_json(root/"complete_inputs.json")["candidate_snapshot"],
                supplement_plan_sha256=sha(plan_path),**metadata_cost(root)))
        checkpoint(state,n,phase=phase,query_and_revision_gaps=gaps,source_or_delivery_gap_sites=len(source_gaps),
                   supplement_registered=plan_path.is_file(),**metadata_cost(root))
    except Exception:
        checkpoint("interrupted",n,phase=phase)
        raise
