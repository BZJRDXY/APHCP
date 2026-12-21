"""Read-only redundancy analysis of an accepted triplet candidate index."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
from itertools import islice
import json
import os
from pathlib import Path
import sqlite3
import time
import zlib

from triplet_manifest import check_seal
from triplet_sources import checked, digest, dump, readonly, require


def sha(data):
    return hashlib.sha256(data).digest()


def begin_db(path, schema):
    # A failed run never replaces a previous result or writes to the candidate DB.
    require(not path.exists(), "Output already exists")
    db = sqlite3.connect(path)
    db.executescript("pragma journal_mode=off; pragma temp_store=memory; pragma cache_size=-262144;" + schema)
    return db


def finish(db, name, meta):
    db.commit()
    require(db.execute("pragma quick_check").fetchall() == [("ok",)], "Invalid side index")
    db.close()
    out = name.with_suffix(".sqlite")
    os.link(name, out)
    name.unlink()
    meta["sha256"], meta["bytes"] = digest(out)
    dump(out.with_suffix(".json"), meta)
    print(json.dumps(meta), flush=True)


def file_hash(row):
    fid, kind, path, fingerprint = row
    raw = Path(path).read_bytes()
    require(sha(raw) == fingerprint, f"File no longer matches candidate index: {path}")
    data = gzip.decompress(raw) if raw[:2] == b"\x1f\x8b" else raw
    require(bool(data), "Empty source")
    return fid, kind, len(raw), len(data), fingerprint if data is raw else sha(data)


def files(args, pin):
    """Hash all referenced assembly/system paths. A common payload does not imply an equal site."""
    start = time.monotonic()
    c = readonly(args.database)
    rows = c.execute("""with used(fid,kind) as (
        select distinct assembly_id,1 from relation
        union all select distinct system_id,2 from holo
        union all select distinct assembly_id,3 from holo where assembly_id is not null)
        select fid,u.kind,path,sha from used u join asset using(fid) order by fid,u.kind""")
    path = args.out / "payloads.building"
    db = begin_db(path, """create table content(fid integer primary key, kind integer, packed integer,
        unpacked integer, payload integer not null);
        create table payload(id integer primary key, plain_sha blob not null);""")
    hashed, seen, counts, refs = {}, set(), Counter(), Counter()
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        while batch := list(islice(rows, 4096)):
            # The same system.cif can be the registered assembly too. Preserve the primary use.
            todo = []
            for fid, kind, fn, raw_sha in batch:
                refs[kind] += 1
                if fid not in seen:
                    todo.append((fid, kind, fn, raw_sha))
                    seen.add(fid)
            for fid, kind, size, plain, key in pool.map(file_hash, todo):
                pk = hashed.setdefault(key, len(hashed) + 1)
                db.execute("insert into content values(?,?,?,?,?)", (fid, kind, size, plain, pk))
                counts[kind] += 1
            if len(seen) // 4096 % 5 == 0:
                print("read", len(seen), round(time.monotonic()-start, 2), flush=True)
    db.executemany("insert into payload values(?,?)", ((n,k) for k,n in hashed.items()))
    require(db.execute("select count(*) from content").fetchone()[0] == len(seen), "File coverage")
    stats = {}
    for k, label in [(1,"apo_assembly"), (2,"holo_system"), (3,"holo_assembly_only")]:
        n, original_bytes, plain_bytes = db.execute(
            "select count(*),sum(packed),sum(unpacked) from content where kind=?", (k,)).fetchone()
        unique, one_per_payload = db.execute("""select count(*),sum(best) from
            (select min(packed) best from content where kind=? group by payload)""", (k,)).fetchone()
        stats[label] = dict(paths=n, payloads=unique, packed_bytes=original_bytes,
                            raw_bytes=plain_bytes, min_packed_bytes=one_per_payload)
    c.close()
    finish(db, path, dict(input_sha=pin, distinct_paths=len(seen), roles=dict(refs),
                          by_use=stats, seconds=round(time.monotonic()-start,3)))


def open_verified(database, folder, verified_sha):
    """Pin once per batch, then use geometry_plan for single observation lookups."""
    report = folder / "verified.json"
    checked(report, verified_sha)
    result = json.loads(report.read_bytes())
    require(result["state"] == "VERIFIED_GEOMETRY_ONLY", "Unverified geometry index")
    checked(database, result["input_sha"])
    groups = folder / "groups.sqlite"
    checked(groups, result["references"]["groups"][0])
    return readonly(database), readonly(groups)


def geometry_plan(candidates, groups, pid, qualified_no):
    """The transform goes from the base Apo to the requested Apo. Keep the requested evidence."""
    item = candidates.execute("""select p.exp_id,cs.assembly,cs.model,r.record_no,r.aid,r.mid
        from relation r join pair p using(pid) join chain_set cs using(cid)
        where r.pid=? and r.qualified_no=?""", (pid, qualified_no)).fetchone()
    require(item is not None, "No qualified observation")
    edge = groups.execute("select base_no,op,reason from pair_geometry where pid=? and qualified_no=?",
                          (pid, qualified_no)).fetchone()
    plan = dict(pid=pid, qualified_no=qualified_no, record_no=item[3], assignment_id=item[4],
                map_id=item[5], base_no=qualified_no, transform=None)
    if edge:
        base, op, reason = edge
        source = candidates.execute("""select assembly,model from relation join chain_set using(cid)
            where pid=? and qualified_no=?""", (pid,base)).fetchone()
        require(source and source[1] == item[2] and base < qualified_no, "Bad base")
        tr = groups.execute("""select target_assembly,payload from action
            where eid=? and assembly=? and model=? and op=?""", (item[0],*source,op)).fetchone()
        require(tr and tr[0] == item[1], "Wrong assembly")
        plan.update(base_no=base, reason=reason, transform=json.loads(zlib.decompress(tr[1])))
    return plan


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for flag in ["database","root","receipt","out","scratch"]:
        p.add_argument("--"+flag, type=Path, required=True)
    p.add_argument("--receipt-sha", required=True)
    p.add_argument("--workers", type=int, default=8)
    p.add_argument("stage", choices=("files", "operators", "cross", "group", "verify", "physical", "atoms"))
    args = p.parse_args()
    require(args.workers > 0, "No workers")
    pin = check_seal(args.database, args.receipt, args.receipt_sha, args.root)["sha256"]
    args.out.mkdir(exist_ok=True, parents=True)
    args.scratch.mkdir(exist_ok=True, parents=True)
    if args.stage == "files":
        files(args, pin)
    elif args.stage in ("physical", "atoms"):
        from triplet_validate_reuse import physical, atoms
        (physical if args.stage == "physical" else atoms)(args, pin)
    elif args.stage in ("operators", "cross"):
        from triplet_symmetry import operators
        operators(args, pin)
    else:
        from triplet_groups import group, verify
        (group if args.stage == "group" else verify)(args, pin)


if __name__ == "__main__":
    main()
