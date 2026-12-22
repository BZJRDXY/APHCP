"""Run a sealed research panel by site. The protected split requires a separate freeze."""
import argparse
from collections import Counter, deque
from concurrent.futures import ProcessPoolExecutor, as_completed
from contextlib import ExitStack, closing
from functools import partial
from itertools import islice
import json
import multiprocessing
import os
from pathlib import Path
import platform
import sqlite3
import time

import gemmi
import numpy as np
import scipy

from triplet_manifest import check_seal
from triplet_motion import code_pin, edge_payload, original_payload, run_site, upstream
from triplet_project import fingerprint
from triplet_sources import checked, digest, dump, readonly, require


SPLITS = {"first8": ("development", "first8.ids", 8),
          "remaining132": ("development", "remaining132.ids", 132),
          "holdout60": ("holdout_after_freeze", "sites.ids", 60)}
TOTALS = dict(records="qualified", base="basic", holo_apo="pass_register",
              apo_apo="edges", within="within", pairs="total_pairs")


def version():
    return dict(python=platform.python_version(), gemmi=gemmi.__version__,
                numpy=np.__version__, scipy=scipy.__version__)


def runner_pin():
    this = Path(__file__).resolve()
    return {**code_pin(), this.name: digest(this)[0]}


def verify_freeze(args):
    if args.subset != "holdout60":
        require(not args.freeze and not args.freeze_pin, "Freeze only for the held split")
        return
    require(args.freeze and args.freeze_pin, "Freeze development before access")
    checked(args.freeze, args.freeze_pin)
    f = json.loads(args.freeze.read_bytes())
    require(f["state"] == "FROZEN_AFTER_DEVELOPMENT" and f["code"] == runner_pin()
            and f["runtime"] == version() and f["jobs"] == args.jobs and f["extra"] == args.extra
            and f["manifest"] == args.manifest_pin and f["ids"] == args.ids_pin,
            "Frozen configuration mismatch")
    for k in ("first8", "remaining132"):
        d = f["development"][k]
        checked(d["completion"], d["sha256"])
        checked(d["review"], d["review_sha256"])
        result = json.loads(Path(d["completion"]).read_bytes())
        audit = json.loads(Path(d["review"]).read_bytes())
        require(result["scope"] == k and result["config"] == audit["config"] and
                len(result["files"]) == SPLITS[k][2], "Development not audited")
        cfg = json.loads(Path(d["completion"]).with_name("run.json").read_bytes())
        require(fingerprint(cfg)==audit["config"] and cfg["code"]==f["code"]
                and cfg["jobs"]==args.jobs and cfg["extra"]==args.extra and
                all(cfg[key]==val for key,val in version().items()), "Development version changed")
    require(f["checks"] and f["policy"], "Missing evaluation protocol")
    for path, pin in f["checks"].items():
        checked(path, pin)


def panel(args):
    verify_freeze(args)
    scope, filename, n = SPLITS[args.subset]
    root = args.panel
    checked(root/"manifest.json", args.manifest_pin)
    manifest = json.loads((root/"manifest.json").read_bytes())
    require(manifest["scope"] == scope and manifest["state"] == "PANEL_ONLY", "Panel scope")
    files = manifest["files"]
    require(files[filename] == args.ids_pin, "Wrong split identity")
    required = {"schema.json", "counts.json", "panel.jsonl", "sites.ids", filename}
    if scope == "development":
        required.update(("first8.ids", "remaining132.ids", "first8.json"))
    for name in required:
        checked(root/name, files[name])
    ids = (root/filename).read_text().splitlines()
    rows = [json.loads(s) for s in (root/"panel.jsonl").read_bytes().splitlines()]
    all_ids = (root/"sites.ids").read_text().splitlines()
    require(len(all_ids) == len(set(all_ids)) == (140 if scope == "development" else 60)
            and all_ids == [r["sid"] for r in rows], "Panel membership")
    totals = json.loads((root/"counts.json").read_bytes())
    require(totals["n"] == len(rows), "Wrong panel size")
    if scope == "development":
        first = (root/"first8.ids").read_text().splitlines()
        tail = (root/"remaining132.ids").read_text().splitlines()
        require(len(first) == 8 and first+tail == all_ids, "Development partition")
        initial = json.loads((root/"first8.json").read_bytes())
        require(initial["n"] == 8, "Wrong pilot count")
        totals = initial if args.subset == "first8" else {k:totals[k]-initial[k] for k in TOTALS.values()}
    selected = set(ids)
    cases = [case for case in rows if case["sid"] in selected]
    require(len(cases) == n and ids == [c["sid"] for c in cases], "Wrong split")
    src = json.loads((root/"schema.json").read_bytes())["upstream"]
    pins = {("register/" if "chain-map" in path else "geometry/" if "redundancy" in path
             else "candidate/")+Path(path).name: sha for path, sha in src.items()}
    require(len(src) == len(pins) == 8, "Input inventory")
    return cases, pins, totals


def stamp(path):
    st = os.stat(path)
    return (st.st_dev, st.st_ino, st.st_size, st.st_mtime_ns, st.st_ctime_ns)


def verify_files(paths):
    for path, mark in paths:
        require(stamp(path) == mark, "Changed immutable input")


def block_budget(cases, extra, sizes=None):
    # Global bound includes every site, even if all large ones start together.
    heavy = {}
    for i,c in enumerate(cases,1):
        mib = (sizes or {}).get(i,0)
        if c["edges"]>=1200 or mib>=32:
            heavy[i] = c["edges"]+80*mib
    slots = Counter()
    for _ in range(extra):
        available = [i for i in heavy if slots[i]<8]
        if not available:
            break
        i = max(available,key=lambda j:heavy[j]/max(slots[j],1))
        slots[i] += 1
    return {i:n for i,n in slots.items() if n>=2}


def init_block(context, code):
    global _context
    require(runner_pin()==code,"Block worker code mismatch")
    _context = context


def batch(pairs):
    return [edge_payload(_context,pair) for pair in pairs]


def process_source(group):
    return original_payload(_context,group)


def blocked(context, pairs, *, jobs, code, models=False):
    # Bounded results, deterministic order, one SQLite writer. Spawn avoids
    # inheriting the open transaction and does not require copying original files.
    with ProcessPoolExecutor(jobs, mp_context=multiprocessing.get_context("spawn"),
                             initializer=init_block, initargs=(context,code)) as pool:
        queue = deque()
        while group := list(islice(pairs,1 if models else 64)):
            queue.append(pool.submit(process_source,group[0]) if models else pool.submit(batch,group))
            if len(queue)>=2*jobs:
                output = queue.popleft().result()
                yield from (output,) if models else output
        for result in queue:
            output = result.result()
            yield from (output,) if models else output


def worker(index, case, paths, dest, config, slots, mib):
    # No inherited SQLite handles, no duplicate whole-database SHA passes per site.
    verify_files(paths)
    require(runner_pin() == config["code"], "Worker code mismatch")
    started = time.process_time()
    prior_cpu = os.times().children_user + os.times().children_system
    with ExitStack() as stack:
        handles = [stack.enter_context(closing(readonly(p))) for p, _ in paths]
        handles[0].row_factory = sqlite3.Row
        db = (tuple(handles[:3]), *handles[3:])
        mapper = partial(blocked,jobs=slots,code=config["code"]) if slots else None
        edge_map = mapper if case["edges"]>=1200 else None
        model_map = partial(mapper,models=True) if mapper and mib>=32 else None
        receipt = run_site(db,case,dest,edge_map=edge_map,model_map=model_map)
    receipt["edge_workers"] = slots if edge_map else 0
    receipt["original_workers"] = slots if model_map else 0
    receipt["source_mib"] = mib
    receipt["children_cpu_s"] = os.times().children_user + os.times().children_system - prior_cpu
    verify_files(paths)
    receipt.update(cpu_s=time.process_time()-started, config=fingerprint(config), finished=time.time())
    dump(dest.with_suffix(".json"), receipt)
    return index, receipt


def resume(path, key, config):
    receipt = path.with_suffix(".json")
    if not receipt.exists():
        if path.exists():
            path.rename(path.with_name(path.name+f".uncommitted.{time.time_ns()}"))
        return None
    data = json.loads(receipt.read_bytes())
    require((data["key"], data["config"]) == (key, fingerprint(config)), "Stale receipt")
    checked(path, data["sha256"])
    return data


def run(args):
    import fcntl
    begin = time.time()
    cases, pins, totals = panel(args)
    out = args.out
    config = dict(manifest=args.manifest_pin, pilot=args.ids_pin, purpose=args.subset,
                  input_pins=pins, code=runner_pin(), freeze=args.freeze_pin, **version(),
                  units=["angstrom", "degree"], jobs=args.jobs, extra=args.extra, domain_pin=None)
    out.mkdir(parents=True, exist_ok=True)
    with ExitStack() as stack:
        lock = stack.enter_context((out/"run.lock").open("a"))
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        prefix = out/"run.json"
        seal = out/"completed.json"
        if prefix.exists():
            require(json.loads(prefix.read_bytes()) == config, "Incompatible restart")
        else:
            require(not list(out.glob("site*")) and not seal.exists(), "Missing run identity")
            dump(prefix, config)
        reg, *others = upstream(args, stack, pins)
        files = [db.execute("pragma database_list").fetchone()[2] for db in (*reg, *others)]
        paths = [(p, stamp(p)) for p in files]
        done, tasks = {}, []
        sizes = {}
        for i,case in enumerate(cases,1):
            sources = reg[0].execute("select distinct apo_path from candidates where sid=?", (case["sid"],))
            sizes[i] = sum(os.stat(p).st_size for p, in sources)/(1<<20)
        slots = block_budget(cases,args.extra,sizes)
        for index, case in enumerate(cases, 1):
            f = out/f"site{index:02}.sqlite"
            if seal.exists():
                require(f.with_suffix(".json").is_file(), "Incomplete sealed result")
            data = resume(f, case["sid"], config)
            if data:
                done[index] = data
            else:
                tasks.append((index, case, paths, f, config, slots.get(index,0),sizes[index]))
        tasks.sort(key=lambda job: -(job[1]["edges"]+80*job[-1]))
        errors = []
        if tasks:
            with ProcessPoolExecutor(args.jobs, mp_context=multiprocessing.get_context("spawn")) as pool:
                jobs = {pool.submit(worker, *job):job[0] for job in tasks}
                for result in as_completed(jobs):
                    i = jobs[result]
                    try:
                        index, data = result.result()
                        require(i == index, "Worker identity")
                        done[i] = data
                        print("DONE", len(done), i, data["seconds"]["total"], flush=True)
                    except Exception as exc:
                        import traceback
                        errors.append(i)
                        print("FAILED", i, repr(exc), flush=True)
                        traceback.print_exception(exc)
        require(not errors and len(done) == len(cases), f"Incomplete cases: {sorted(errors)}")
        ordered = [done[i] for i in range(1,len(cases)+1)]
        counts = sum((Counter(v["counts"]) for v in ordered), Counter())
        for k, field in TOTALS.items():
            require(counts[k] == totals[field], f"Mismatch: {field}")
        require(config["code"] == runner_pin(), "Code changed")
        panel(args)
        verify_files(paths)
        check_seal(args.source, args.source.parent/"acceptance.json", pins["candidate/acceptance.json"],
                   args.closeout)
        if seal.exists():
            old = json.loads(seal.read_bytes())
            require(old["files"] == ordered and old["config"] == fingerprint(config)
                    and old["totals"] == dict(counts), "Change to sealed results")
        else:
            dump(seal, dict(config=fingerprint(config), scope=args.subset, totals=dict(counts),
                            files=ordered, last_invocation_start=begin, finished=time.time()))
        print("SEALED", counts, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("source","geometry","register","closeout","panel","out"):
        p.add_argument("--"+name, type=Path, required=True)
    p.add_argument("--subset", choices=SPLITS, required=True)
    p.add_argument("--manifest-pin", required=True)
    p.add_argument("--ids-pin", required=True)
    p.add_argument("--jobs", type=int, default=1, choices=range(1, 17))
    p.add_argument("--extra", type=int, default=0, choices=range(49),
                   help="Global extra processes for splitting large direct comparison sets")
    p.add_argument("--freeze", type=Path)
    p.add_argument("--freeze-pin")
    run(p.parse_args())
