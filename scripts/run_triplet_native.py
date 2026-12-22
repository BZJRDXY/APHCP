"""Build a private, versioned SQLite pilot from the signed structural inventory."""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, wait, FIRST_COMPLETED
from contextlib import closing
import json
import multiprocessing
import os
from pathlib import Path
import sqlite3
import time
import traceback

from triplet_native import SCHEMA, create_record, insert
from triplet_sources import checked, digest, dump, readonly, require
from triplet_manifest import check_seal
from triplet_project import compact, fingerprint


def runtime():
    import platform
    import gemmi
    import numpy
    import scipy
    directory=Path(__file__).resolve().parent
    sources={p.name:digest(p)[0] for p in sorted(directory.glob("triplet*.py"))
             if p.name!="triplet_native_read.py"}
    sources[Path(__file__).name]=digest(__file__)[0]
    return dict(code=sources,python=platform.python_version(),gemmi=gemmi.__version__,
                numpy=numpy.__version__,scipy=scipy.__version__)


def roster(panel,pin):
    checked(panel,pin)
    items=[json.loads(line) for line in panel.read_bytes().splitlines()]
    require([r["trial"] for r in items]==list(range(1,len(items)+1)) and items,"Trial keys")
    require(len({(r["pid"],r["qualified_no"]) for r in items})==len(items),"Repeated relation")
    return items


def gate(args):
    checked(args.pins,args.pin_sha)
    pins=json.loads(args.pins.read_bytes())
    def pin(p):
        return pins[str(p)]
    for name in ("chains.sqlite","mapping.sqlite","verified.json"):
        p=args.register/name
        checked(p,pin(p))
    base=args.source
    result=check_seal(base,base.parent/"acceptance.json",pin(base.parent/"acceptance.json"),args.closeout)
    require(result["sha256"]==pin(base),"Unexpected source version")
    with closing(readonly(base)) as c:
        src=json.loads(c.execute("select value from metadata where key='source'").fetchone()[0])
    return Path(src["pair_index"]["path"])


def bounded(pool,jobs,n):
    work=iter(jobs)
    active={}
    while True:
        while len(active)<2*n:
            task=next(work,None)
            if task is None:
                break
            active[pool.submit(create_record,task)]=task[0]
        if not active:
            return
        ready,_=wait(active,return_when=FIRST_COMPLETED)
        for f in ready:
            yield active.pop(f),f


def account(db,rows):
    actual=db.execute("select trial,sid,pid,qualified_no,flags from sample order by trial").fetchall()
    require(actual==[(x["trial"],x["sid"],x["pid"],x["qualified_no"],x["flags"]) for x in rows],"Incomplete roster")
    require(not db.execute("pragma foreign_key_check").fetchall(),"Broken reference")
    require(db.execute("pragma integrity_check").fetchall()==[("ok",)],"Database integrity")
    return dict(trials=len(actual),sites=len({s[1] for s in actual}),
                arms=dict(Counter(x["arm"] for x in rows)),
                motion=dict(db.execute("select motion,count(*) from sample group by motion")),
                assets=db.execute("select count(*) from asset").fetchone()[0])


def run(args):
    import fcntl
    start=time.time()
    rows=roster(args.panel,args.panel_sha)
    config=dict(format="aphcp-native-1",panel=args.panel_sha,sources=args.pin_sha,**runtime())
    out=args.output.absolute()
    require(out.parent.is_dir(),"Missing output parent")
    part=out.with_name(out.name+".building")
    final=out.with_suffix(".sealed.json")
    marker=out.with_suffix(".pending.json")
    with out.with_suffix(".lock").open("a") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        require(not final.exists(),"Sealed output")
        pair_index=gate(args)
        # Interrupted after committing the database, before the detached seal.
        if out.exists():
            require(not part.exists() and marker.is_file(),"Not an unfinished commit")
            expected=json.loads(marker.read_bytes())
            require(expected["config"]==fingerprint(config),"Incompatible pending snapshot")
            checked(out,expected["sha256"])
            with closing(readonly(out)) as db:
                require(dict(db.execute("select * from metadata")).get("config")==compact(config),"Version")
                result=account(db,rows)
            require(not out.is_symlink() and out.stat().st_nlink==1 and
                    out.stat().st_uid==os.getuid(),"Foreign or linked destination")
            print("recovered after rename",flush=True)
        else:
            existing=part.exists()
            with closing(sqlite3.connect(part)) as db:
                db.execute("pragma foreign_keys=on")
                if existing:
                    require(dict(db.execute("select * from metadata")).get("config")==compact(config),"Stale run")
                    require(db.execute("pragma quick_check").fetchone()==("ok",),"Broken checkpoint")
                else:
                    db.execute("pragma page_size=4096")
                    db.executescript(SCHEMA)
                    db.execute("insert into metadata values('config',?)",(compact(config),))
                    db.commit()
                done={v[0] for v in db.execute("select trial from sample")}
                jobs=[(x,args.source,args.register,pair_index) for x in rows if x["trial"] not in done]
                errors=[]
                print("resuming",len(done),"remaining",len(jobs),flush=True)
                if jobs:
                    with ProcessPoolExecutor(args.jobs,mp_context=multiprocessing.get_context("spawn")) as pool:
                        for item,future in bounded(pool,jobs,args.jobs):
                            try:
                                result=future.result()
                                require(result[0]==item,"Task mismatch")
                                with db:
                                    insert(db,result)
                                done.add(item["trial"])
                            except Exception as exc:
                                if isinstance(exc,(NameError,ImportError,sqlite3.DatabaseError)):
                                    raise
                                errors.append(item["trial"])
                                print("FAILED",item["trial"],repr(exc),flush=True)
                                traceback.print_exception(exc)
                            if len(done)%100==0 or len(done)==1:
                                print(len(done),time.time()-start,part.stat().st_size,flush=True)
                    require(not errors,f"Incomplete {errors}")
                result=account(db,rows)
            after=runtime()
            require(after=={k:config[k] for k in after},"Changed code during run")
            checked(args.panel,args.panel_sha)
            gate(args)
            require(not out.exists(),"Output appeared during build")
            dump(marker,dict(config=fingerprint(config),sha256=digest(part)[0]))
            os.rename(part,out)
        out.chmod(0o400)
        result.update(started=start,finished=time.time(),config=fingerprint(config),
                      sha256=digest(out)[0],size=out.stat().st_size,
                      allocated=out.stat().st_blocks*512,jobs=args.jobs)
        dump(final,result)
        marker.unlink()
        print(result,flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("panel","pins","source","register","closeout","output"):
        p.add_argument("--"+name,required=True,type=Path)
    for name in ("panel-sha","pin-sha"):
        p.add_argument("--"+name,required=True)
    p.add_argument("--jobs",type=int,choices=range(1,65),default=8)
    run(p.parse_args())
