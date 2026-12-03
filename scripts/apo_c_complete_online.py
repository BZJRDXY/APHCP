"""Freeze discovery and reuse the Apo source and delivery scheduler for whole sites."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import hashlib
import json
import time

import requests

from apo_c_complete_site import discover_complete, verify_complete_inputs
from apo_c_pilot import cache_get, now, open_catalog, read_json, sha
from apo_c_site_fetch import screen_as_ready
from apo_c_use_decisions import current_decisions, live_index
from holo_archive_runtime import durable_json


def entry_metadata(root, entries):
    query = ("{entries(entry_ids:" + json.dumps(entries) + "){rcsb_id rcsb_accession_info"
             "{major_revision minor_revision initial_release_date} exptl{method} rcsb_entry_info"
             "{resolution_combined structure_determination_methodology experimental_method}}}")
    name = "core_entries/" + hashlib.sha256(query.encode()).hexdigest()

    def validate(body, status):
        rows = json.loads(body)["data"]["entries"]
        if not isinstance(rows, list):
            raise ValueError("missing RCSB revision response")
        seen = set()
        for row in rows:
            info = row["rcsb_accession_info"]
            if (row["rcsb_id"] not in entries or row["rcsb_id"] in seen
                    or any(type(info.get(k)) is not int for k in ("major_revision","minor_revision"))):
                raise ValueError("revision response has an unknown, duplicate or unversioned entry")
            seen.add(row["rcsb_id"])

    body, trace = cache_get(root, name, "https://data.rcsb.org/graphql", params={"query":query}, validate=validate)
    return {row["rcsb_id"]:row for row in json.loads(body)["data"]["entries"]},trace


def freeze_complete_online(root, cfg, stop):
    roster = read_json(root/"complete_holo_inputs.json")
    proof_files = ("run.json","complete_holo_inputs.json","holo_role_review.json","use_decisions.json")
    for name, digest in cfg["holo_input_sha256"].items():
        if sha(root/name) != digest:
            raise ValueError(f"Holo-only input changed: {name}")
    if not roster:
        raise ValueError("empty complete Holo roster")
    with open_catalog(Path(cfg["catalog"])) as db:
        for sid, case in roster.items():
            row = db.execute("SELECT pdb_id,error_message,output_uri FROM run_item WHERE object_id=? "
                "AND stage='STRUCTURE_OBSERVATION' AND output_uri IS NOT NULL "
                "ORDER BY updated_at DESC,run_id DESC LIMIT 1",(sid,)).fetchone()
            if row is None or case["id"]!=sid or row[0]!=case["pdb"] or row[2]!=case["system_uri"]:
                raise ValueError("submitted Holo is outside the frozen registry")
            fixed = json.loads(row[1])
            source = fixed["files"]["source_mmcif"]
            if case["identity"]!=fixed["identity"] or (case["source_uri"],case["identity"]["source_sha256"])!=(
                    source["path"],source["sha256"]):
                raise ValueError("submitted Holo source differs from its sealed observation")

    (root/"complete_search").mkdir(exist_ok=True)
    def discover(sid):
        target=root/"complete_search"/(sid.replace(":","_")+".json")
        if target.is_file():
            return sid,read_json(target)
        if stop():
            return sid,None
        row = None
        for attempt in range(2):
            try:
                row=discover_complete(root,sid)
            except (OSError,RuntimeError,ValueError,requests.RequestException) as error:
                row={"status":"TECHNICAL_QUERY_FAILURE","entities":{},"reason":str(error)}
            else:
                break
        durable_json(target,row)
        return sid,row

    with ThreadPoolExecutor(max_workers=4) as pool:
        routes=dict(pool.map(discover,roster))
        if stop() or any(row is None for row in routes.values()):
            return False
        chosen={sid:sorted(row["entities"])[:cfg["candidate_limit"]] for sid,row in routes.items()}
        ids=sorted({p for candidates in chosen.values() for p in candidates})
        chunks=[ids[i:i+60] for i in range(0,len(ids),60)]
        def metadata(entries):
            for attempt in range(2):
                if stop():
                    return {}, None
                try:
                    return entry_metadata(root,entries)
                except (OSError,RuntimeError,ValueError,KeyError,requests.RequestException) as error:
                    last=str(error)
            return {},{"status":"TECHNICAL_METADATA_FAILURE","entries":entries,"reason":last}
        fetched=list(pool.map(metadata,chunks))
    if stop() or any(trace is None for _,trace in fetched):
        return False
    entries={p:row for batch,_ in fetched for p,row in batch.items()}
    pinned={}
    for pdb,row in entries.items():
        info=row["rcsb_accession_info"]
        version=f'{info["major_revision"]}.{info["minor_revision"]}'
        pinned[pdb]={"pdb":pdb,"revision":version,"source":None,"receipt":None,"origin":"frozen_revision"}
    pairs={sid:[p for p in chosen[sid] if p in pinned] for sid in roster}
    outcomes={sid:{"status":row["status"],"found":len(row["entities"]),"budget_selected":len(chosen[sid]),
                   "revision_gaps":sorted(set(chosen[sid])-pinned.keys())} for sid,row in routes.items()}
    discovery=dict(routes=routes,entry_metadata_traces=[trace for _,trace in fetched],
                   discovered_unique=len({p for row in routes.values() for p in row["entities"]}),
                   pinned_unique=len(pinned),registered_utc=now())
    files={"complete_discovery.json":discovery,"complete_pairs.json":pairs,"sources.json":pinned,
           "metadata.json":entries,"discovery_outcomes.json":outcomes}
    for name,value in files.items():
        durable_json(root/name,value)
    artifacts=[*files,*proof_files]
    if (root/"reviewed_holo_complete_scope.json").is_file():
        artifacts.append("reviewed_holo_complete_scope.json")
    durable_json(root/"complete_inputs.json",dict(max_assignments=cfg["max_assignments"],max_assemblies=cfg["max_assemblies"],
        catalog=cfg["catalog"],artifacts={name:sha(root/name) for name in artifacts},
        code=cfg["code"],online_policy_sha256=sha(root/"online_policy.json")))
    return True


def complete_online(root, options, *, resume):
    settings=root/"online_policy.json"
    pause=root/"pause.request.json"
    current_decisions(root,required=True)
    if settings.is_file():
        registered=read_json(settings)
        if not resume:
            raise ValueError("complete-site Run is already registered; use --resume")
        options=registered["options"]
        if not options.get("complete"):
            raise ValueError("Run was registered for a different screening mode")
    else:
        if resume:
            raise ValueError("complete-site Run has no frozen online registration")
        allowed=("run.json","complete_holo_inputs.json","holo_role_review.json","use_decisions.json",
                 "reviewed_holo_complete_scope.json")
        for forbidden in ("complete_pairs.json","sources.json","metadata.json","complete_discovery.json","complete_inputs.json"):
            if (root/forbidden).exists():
                raise ValueError("online complete-site discovery requires only Holo inputs")
        code=Path(__file__).parent
        options=options | {"complete":True,"catalog":read_json(root/"run.json")["catalog"],
                 "max_assignments":32,"max_assemblies":80,"cache_before":
                     options["cache_before"] if options["cache_before"] is not None else time.time(),
                 "holo_input_sha256":{n:sha(root/n) for n in allowed if (root/n).is_file()},
                 "code":{p.name:sha(p) for p in sorted(code.glob("*.py"))}}
        registered=dict(options=options,started_utc=now(),stop_epoch=time.time()+options["wall_seconds"],
                        use_decisions=current_decisions(root,required=True).binding)
        durable_json(settings,registered)

    for name, checksum in options["code"].items():
        if sha(Path(__file__).with_name(name))!=checksum:
            raise ValueError(f"online code changed: {name}")
    for name, checksum in options["holo_input_sha256"].items():
        if sha(root/name)!=checksum:
            raise ValueError(f"registered Holo inputs changed: {name}")
    if resume:
        pause.unlink(missing_ok=True)
    def stop():
        return pause.exists() or time.time()>=registered["stop_epoch"]
    def checkpoint(state, n):
        durable_json(root/"online_status.json",dict(state=state,candidate_relations=n,
            started_utc=registered["started_utc"],updated_utc=now(),mode="complete_sites"))

    n=0
    try:
        checkpoint("running",0)
        if not (root/"complete_inputs.json").is_file() and not freeze_complete_online(root,options,stop):
            checkpoint("paused",0)
            return
        verify_complete_inputs(root)
        bindings=read_json(root/"complete_inputs.json")
        if bindings["online_policy_sha256"]!=sha(settings):
            raise ValueError("online policy changed since candidate freeze")
        pairs=read_json(root/"complete_pairs.json")
        metadata,pins=read_json(root/"metadata.json"),read_json(root/"sources.json")
        routes=read_json(root/"complete_discovery.json")["routes"]
        # Interleave candidates from different Holo targets before the existing priority scheduler.
        nmax=max(map(len,pairs.values()),default=0)
        jobs=[]
        for i in range(nmax):
            for sid, row in pairs.items():
                if i>=len(row):
                    continue
                pdb=row[i]
                jobs.append((root,sid,pdb,routes[sid]["entities"][pdb],pins[pdb],metadata[pdb],False))
        n=len(jobs)
        checkpoint("running",n)
        finished=screen_as_ready(root,jobs,options["workers"],options["fetch_workers"],options["fetch_attempts"],
             options["fetch_deadline"],Path(options["cache_runs"]) if options["cache_runs"] else None,
             options["cache_before"],catalog=options["catalog"],pause=stop,started_utc=registered["started_utc"],
             complete=True,network_revision_limit=options["network_revision_limit"])
        durable_json(root/"controlled_use_index.json",live_index(root))
        has_delivery_gaps=any(root.glob("by_site/*/deliveries/*.technical.json"))
        checkpoint(("delivery_pending" if has_delivery_gaps else "screened") if finished else "paused",n)
    except Exception:
        checkpoint("interrupted",n)
        raise
