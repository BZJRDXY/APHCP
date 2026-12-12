
"""Dispatch one frozen ordinary Holo cohort through the normal Apo stages."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from contextlib import contextmanager
from threading import Event, Thread, Timer
import shutil
import re
import time

from apo_c_complete_discovery import revision_records
from apo_c_complete_online import log_metadata_traffic, metadata_cost
from apo_c_coordinate_screen import run_screen
from apo_c_discovery_routes import holo_role_reviews, ordinary_admission, ordinary_route
from apo_c_pilot import RcsbPageError, now, read_json, sha
from apo_c_site_run import site_name, site_path, writer_lock
from apo_c_use_decisions import controlled_locator, current_decisions, live_index
from holo_archive_runtime import durable_json
import requests

INPUTS=("samples.json","run.json","use_decisions.json")
DISCOVERY=("holo_admission.json","discovery_outcomes.json","sample.json","metadata.json","sources.json")


def seal_files(root, names):
    return {str(Path(name)):sha(root/name) for name in names}


def discover_ordinary_route(root, case, prechecked, stop):
    failures = []
    for _ in range(2):
        if stop():
            return None, {"status": "QUERY_DEADLINE", "query_attempt_failures": failures}
        try:
            route, note = ordinary_route(root, case, prechecked, sequence_if_at_most=8,
                verify_deposited_pair=True, recover_deposited_site=True, recover_exact_sequence=True)
        except (OSError, RuntimeError, ValueError, requests.RequestException) as error:
            failures.append(str(error))
            cause = error.__cause__ if isinstance(error, RcsbPageError) else error
            if not isinstance(cause, (requests.Timeout, requests.ConnectionError)):
                break
        else:
            if failures:
                note["query_attempt_failures"] = failures
            return route, note
    return None, {"status": "TECHNICAL_QUERY_FAILURE", "reason": failures[-1],
                  "query_attempt_failures": failures}


def register(args, root):
    freeze=args.freeze.resolve(strict=True)
    info=read_json(freeze)
    roster=freeze.parent/(args.batch+".json")
    if sha(roster)!=info["files"][roster.name]:
        raise ValueError("Holo sample roster fingerprint differs")
    samples = read_json(roster)
    if not 1 <= len(samples) <= 100 or len({row['id'] for row in samples}) != len(samples):
        raise ValueError("expected one frozen batch of 1 to 100 distinct Holo sites")
    catalog=Path(info["catalog"]); stat=catalog.stat()
    if (stat.st_size,stat.st_mtime_ns)!=(info["catalog_size_bytes"],info["catalog_mtime_ns"]):
        raise ValueError("published Holo catalog no longer matches the frozen snapshot")
    code=Path(__file__).parent
    registration=dict(freeze_sha256=sha(freeze), roster_sha256=sha(roster), catalog=str(catalog),
        code=seal_files(code,[p.name for p in sorted(code.glob("apo_c_*.py"))]
                        +["holo_archive_runtime.py","holo_source_mapping.py","holo_v1_export.py",
                          "verify_apo_c_coordinate_screen.py","verify_apo_c_autopilot.py"]),
        use_policy_sha256=sha(args.policy), shared_fetch_root=str(args.shared_pool.resolve()),
        cache_runs=str(args.cache_runs.resolve()), cache_before=args.cache_before,
        workers=args.workers, fetch_workers=args.fetch_workers, max_fetch_attempts=args.attempts,
        fetch_deadline=args.fetch_seconds, candidate_limit=args.candidate_limit,
        coordinate_revisions=args.coordinate_revisions, discovery_s=args.discovery_seconds,
        dispatch_s=args.dispatch_seconds)
    if getattr(args, "readback_workers", 0):
        registration["readback_workers"] = args.readback_workers
    if getattr(args, "release_retry_slot", False):
        registration["release_retry_slot"] = True
    review_path=getattr(args,'role_review',None)
    inputs=INPUTS
    role_config={}
    for flag in ("ordinary_assembly_cache", "sifts_candidate_cache"):
        if value := getattr(args, flag, None):
            role_config[flag] = str(value.resolve())
    if getattr(args, "gzip_assemblies", False):
        role_config["gzip_assemblies"] = True
    if getattr(args, "review_three_anchor_neighbor", False):
        role_config["review_three_anchor_neighbor"] = True
    registration.update(role_config)
    if getattr(args, "compress_screen_evidence", False):
        role_config["compress_screen_evidence"] = True
        registration["compress_screen_evidence"] = True
    if review_path is not None:
        role_config['holo_role_review_sha256']=sha(review_path)
        registration.update(role_config)
        inputs=(*INPUTS,'holo_role_review.json')
    path=root/"dispatch_registration.json"
    if path.is_file():
        stored=read_json(path)
        if stored["configuration"]!=registration or stored["inputs"]!=seal_files(root,inputs):
            raise ValueError("frozen dispatch registration changed")
        return registration,stored["started_epoch"]
    started=time.time()
    root.mkdir(mode=0o700,exist_ok=True)
    for dest,source in (("samples.json",roster),("use_decisions.json",args.policy)):
        shutil.copyfile(source,root/dest)
    decision=read_json(root/"use_decisions.json")
    if review_path is not None:
        shutil.copyfile(review_path,root/'holo_role_review.json')
    durable_json(root/"run.json",dict(catalog=str(catalog), component_route="cofactor",
        route_complete_nearby_copies=True, review_native_ends=True, review_peripheral_context=True,
        review_deep_overlap=True, review_site_variants=True, review_candidate_conformers=True,
        measure_closed_site=True,
        use_decisions=dict(version=decision["version"],sha256=sha(root/"use_decisions.json")),**role_config))
    durable_json(path,dict(configuration=registration, inputs=seal_files(root,inputs), started_epoch=started,
                           started_utc=now()))
    return registration,started


def discover(root, cfg, until):
    seal=root/"dispatch_discovery.json"
    if seal.is_file():
        for name,checksum in read_json(seal)["files"].items():
            if sha(root/name)!=checksum:
                raise ValueError("frozen ordinary discovery files changed")
        return
    samples=read_json(root/"samples.json")
    if len({c["id"] for c in samples})!=len(samples):
        raise ValueError("repeated Holo System in natural roster")
    stop=lambda:time.time()>=until
    reviews=holo_role_reviews(root,read_json(root/'run.json'))

    def inspect(case):
        prechecked, admission=ordinary_admission(case,cfg["catalog"],reviews.get(case['id']))
        if admission["status"]!="READY_FOR_DISCOVERY":
            return admission,None,{"status":admission["status"],"reasons":admission["reasons"]}
        route,note=discover_ordinary_route(root,case,prechecked,stop)
        if route is not None:
            candidates=sorted(route["entities"])
            selected=candidates[:cfg["candidate_limit"]]
            route=dict(route,discovery_entities=route["entities"],entities={p:route["entities"][p] for p in selected})
            note.update(full_candidates=len(candidates), candidate_budget_omitted=candidates[len(selected):])
        return admission,route,note

    with log_metadata_traffic(root),ThreadPoolExecutor(4) as pool:
        results=list(pool.map(inspect,samples))
        wanted={p for _,route,_ in results if route for p in route["entities"]}
        records,gaps=revision_records(root,wanted,stop,pool)
    metadata={k:r["metadata"] for k,r in records.items()}
    pins={}
    for pdb,row in metadata.items():
        revision=row["rcsb_accession_info"]
        pins[pdb]=dict(pdb=pdb,revision=f'{revision["major_revision"]}.{revision["minor_revision"]}',
                       source=None,receipt=None,origin="frozen_revision")
    rows,admissions,outcomes,paths=[],{},{},[]
    for case,(admission,route,note) in zip(samples,results):
        sid=case["id"]
        admissions[sid]=admission
        outcomes[sid]=note
        if route is None:
            continue
        note["revision_gaps"]={p:gaps[p] for p in route["entities"] if p in gaps}
        folder=Path("queries")/site_name(sid)
        (root/folder).mkdir(parents=True,exist_ok=True)
        durable_json(root/folder/"discovered.json",route)
        chosen={p:v for p,v in route["entities"].items() if p in pins}
        note["pinned_candidates"] = len(chosen)
        durable_json(root/folder/"used.json",dict(route,entities=chosen))
        paths.extend([folder/"discovered.json",folder/"used.json"])
        rows.append(dict(case=case,accession=route["accession"]))
    artifacts=dict(
        sample=rows,metadata=metadata,sources=pins,discovery_outcomes=outcomes,
        holo_admission=dict(catalog=cfg["catalog"],inputs_sha256=sha(root/"samples.json"),
                            role_reviews_sha256=cfg.get('holo_role_review_sha256'),sites=admissions))
    for name,value in artifacts.items():
        durable_json(root/(name+".json"),value)
    durable_json(seal,dict(files=seal_files(root,(*DISCOVERY,*paths)), metadata=metadata_cost(root),
                           frozen_utc=now()))


def closeout(root):
    index=live_index(root)
    policy=current_decisions(root,required=True)
    firsts=[]
    for row in index["sites"]:
        if not (first:=row["first"]):
            continue
        sid,pdb=row["system_id"],first["pdb"]
        receipt=Path(first["receipt"])
        digest=sha(receipt)
        located=controlled_locator(root,dict(system_id=sid,candidate=pdb,copy=first["eligible_instances"][0],
                                           pair_sha256=digest),policy)
        original=located["apo_original"]
        if sha(Path(original["path"]))!=original["sha256"]:
            raise ValueError("consumer original no longer matches its fingerprint")
        firsts.append(dict(system_id=sid,pdb=pdb,receipt_sha256=digest,
                           original_sha256=original["sha256"], historical_verified_utc=first["historical_verified_utc"]))
    if {row["system_id"] for row in index["sites"]}!={row["id"] for row in read_json(root/"samples.json")}:
        raise ValueError("consumer index does not cover the frozen natural roster")
    by_site={}
    for row in index["sites"]:
        sid=row["system_id"]; local=site_path(root,sid)
        files=sorted((local/"screen").glob("*/screen.json"))
        technical={}
        measurements={}
        limited={}
        for path in files:
            measured=read_json(path)
            measurements[measured["pdb"]]=measured["status"]
            if measured["status"]=="TECHNICAL":
                technical[measured["pdb"]]=measured["reasons"]
            if measured.get("observed_conformation_evidence"):
                limited[measured["pdb"]] = dict(
                    screen_sha256=sha(path), evidence_fields=["observed_conformation_evidence"],
                    observations=len(measured["observed_conformation_evidence"]))
        for path in (local/"deliveries").glob("*.technical.json"):
            row_gap=read_json(path)
            technical[row_gap["pdb"]]=[row_gap["reason"]]
        by_site[sid]=dict(measurements=measurements,technical=technical,first=row["first"],
                          limited_evidence=limited)
    durable_json(root/"dispatch_consumer_index.json",index)
    artifacts=["dispatch_registration.json","dispatch_discovery.json","online_policy.json","online_status.json",
               "site_inputs.json","resolved_sources.json","site_ranking.json","dispatch_metrics.json",
               "dispatch_consumer_index.json","source_delivery_cost.json","screen_cost.json"]
    available=[name for name in artifacts if (root/name).is_file()]
    durable_json(root/"dispatch_closeout.json",dict(firsts=firsts, by_site=by_site,
        discovery=read_json(root/"discovery_outcomes.json"),metadata=metadata_cost(root),
        screen=read_json(root/"online_status.json"),files=seal_files(root,available),
        frozen_utc=now()))


@contextmanager
def dispatch_budget(root, cfg, original_start):
    """Charge active work only. Reserve the next slice before starting it.

    The dispatch lock serializes readers. A killed worker may lose one prepaid
    slice, but waiting overnight does not use a new worker's remaining time.
    Old registrations without checkpoints keep their original time limit.
    """
    registration = root / "dispatch_registration.json"
    path = root / "dispatch_time.json"
    fingerprint = sha(registration)
    budget = cfg["dispatch_s"]
    if path.is_file():
        saved = read_json(path)
        if saved["registration_sha256"] != fingerprint:
            raise ValueError("dispatch time ledger belongs to another registration")
        used = saved["charged_seconds"]
        if not 0 <= used <= budget:
            raise ValueError("invalid active dispatch time ledger")
    else:
        used = max(0, time.time() - original_start)
    if used >= budget:
        raise TimeoutError("registered ordinary dispatch time exhausted before continuing")
    start = time.monotonic()
    stop = Event()
    errors = []

    def record(reserve):
        charged = min(budget, used + time.monotonic() - start + reserve)
        durable_json(path, dict(registration_sha256=fingerprint,
                                charged_seconds=charged, active=bool(reserve)))

    def checkpoint():
        while not stop.wait(15):
            try:
                record(30)
            except OSError as error:
                errors.append(error)
                durable_json(root / "pause.request.json", {"reason": "time_accounting_failed"})
                break

    record(30)
    thread = Thread(target=checkpoint, daemon=True)
    thread.start()
    try:
        yield start - used
    finally:
        stop.set()
        thread.join()
        record(0)
    if errors:
        raise errors[0]


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run",type=Path)
    parser.add_argument("--freeze",type=Path,required=True)
    parser.add_argument("--batch",required=True)
    parser.add_argument("--policy",type=Path,required=True)
    parser.add_argument("--role-review",type=Path)
    parser.add_argument("--shared-pool",type=Path,required=True)
    parser.add_argument("--cache-runs",type=Path,required=True)
    parser.add_argument("--cache-before",type=float,required=True)
    parser.add_argument("--workers",type=int,default=8)
    parser.add_argument("--fetch-workers",type=int,default=4)
    parser.add_argument("--attempts",type=int,default=2)
    parser.add_argument("--fetch-seconds",type=float,default=90)
    parser.add_argument("--release-retry-slot",action="store_true")
    parser.add_argument("--compress-screen-evidence",action="store_true")
    parser.add_argument("--ordinary-assembly-cache", type=Path)
    parser.add_argument("--sifts-candidate-cache", type=Path)
    parser.add_argument("--gzip-assemblies", action="store_true")
    parser.add_argument("--review-three-anchor-neighbor", action="store_true")
    parser.add_argument("--candidate-limit",type=int,default=256)
    parser.add_argument("--readback-workers", type=int, default=0)
    parser.add_argument("--coordinate-revisions",type=int,required=True)
    parser.add_argument("--discovery-seconds",type=int,required=True)
    parser.add_argument("--dispatch-seconds",type=int,required=True)
    args=parser.parse_args()
    if not re.fullmatch(r"smoke|natural_(?:0[1-9]|10)|part_[0-9]{6}", args.batch):
        parser.error("batch must be smoke, natural_01..10, or part_NNNNNN")
    if (not 1<=args.workers<=32 or not 1<=args.fetch_workers<=4 or not 1<=args.attempts<=2
            or not 0<args.fetch_seconds<=90 or args.coordinate_revisions<0 or args.candidate_limit<1
            or not 0<args.discovery_seconds<args.dispatch_seconds or not 0 <= args.readback_workers <= 8):
        parser.error("invalid ordinary dispatch resource envelope")
    root=args.run.resolve()
    with writer_lock(root/".dispatch.lock"):
        cfg,start=register(args,root)
        if (close:=root/"dispatch_closeout.json").is_file():
            stored=read_json(close)
            if stored["screen"]["state"]=="screened":
                for name,checksum in stored["files"].items():
                    if sha(root/name)!=checksum:
                        raise ValueError("ordinary dispatch closeout inputs changed")
                print(sha(close))
                return
        with dispatch_budget(root, cfg, start) as active_start:
            discover(root, cfg, time.time() + active_start + cfg["discovery_s"] - time.monotonic())
            remaining = active_start + cfg["dispatch_s"] - time.monotonic()
            if remaining<=0:
                raise TimeoutError("registered ordinary dispatch time exhausted before continuing")
            timer=Timer(remaining,lambda:durable_json(root/"pause.request.json",{"reason":"dispatch_deadline"}))
            timer.daemon=True
            timer.start()
            try:
                with writer_lock(root/".site-writer.lock"),log_metadata_traffic(root):
                    run_screen(root,cfg["workers"],True,online=True,fetch_workers=cfg["fetch_workers"],
                        max_attempts=cfg["max_fetch_attempts"],deadline=cfg["fetch_deadline"],
                        cache_runs=Path(cfg["cache_runs"]),cache_before=cfg["cache_before"],
                        shared_fetch_root=Path(cfg["shared_fetch_root"]),network_revision_limit=cfg["coordinate_revisions"],
                        require_use_policy=True,log_worker_metadata=True,
                        async_delivery=bool(cfg.get("readback_workers")),
                        delivery_workers=cfg.get("readback_workers", 1),
                        release_retry_slot=cfg.get("release_retry_slot", False),
                        resume=(root/"online_policy.json").is_file())
            finally:
                timer.cancel()
                timer.join()
            state=read_json(root/"online_status.json")["state"]
            if state != "screened":
                raise RuntimeError(f"ordinary dispatch incomplete: {state}; resume with the frozen registration")
            closeout(root)
            print(sha(root/"dispatch_closeout.json"))


if __name__=="__main__":
    main()
