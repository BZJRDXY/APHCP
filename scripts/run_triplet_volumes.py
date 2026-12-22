"""Checkpointed native volume writer. Input is a signed, bounded, explicit trial list."""
import argparse
from collections import Counter,defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from contextlib import ExitStack,closing
import errno
import json
import multiprocessing
import os
from pathlib import Path
import sqlite3
import time

from run_triplet_native import gate, roster, runtime
from triplet_native import BatchCache,create_record
from triplet_project import compact,fingerprint
from triplet_sources import checked,digest,dump,require,readonly
from triplet_volumes import (CATALOG, Reader, commit_batch, member_key, new_file,
                             object_path, publish, scientific_id)


def group_jobs(items,limit):
    groups=defaultdict(list)
    for v in items:
        groups[v["sid"]].append(v)
    for group in groups.values():
        for i in range(0,len(group),limit):
            yield group[i:i+limit]


def split_heavy(chunks,sizes,limit=8*1024*1024):
    """Bound combined source bytes per cache lifetime. A single relation stays intact."""
    for group in chunks:
        block=[]
        used=0
        for row in group:
            size=sizes[row["pid"]]
            if block and used+size>limit:
                yield block
                block=[]
                used=0
            block.append(row)
            used+=size
        if block:
            yield block


def schedule(items,source,limit):
    """Dispatch expensive originals early, keep trial IDs unchanged."""
    chunks=list(group_jobs(items,limit))
    sizes={}
    with closing(readonly(source)) as c:
        for row in items:
            match=c.execute("""select a.path,b.path,h.sid from pair p join holo h using(hid)
                               join asset a on p.source_id=a.fid join asset b on h.source_id=b.fid
                               where p.pid=?""",(row["pid"],)).fetchone()
            require(match and row["sid"]==match[2],"Source key")
            sizes[row["pid"]]=sum(Path(v).stat().st_size if Path(v).is_file() else 0 for v in match[:2])
    chunks=list(split_heavy(chunks,sizes))
    chunks.sort(key=lambda g:-sum(sizes[x["pid"]] for x in g))
    return chunks


def compute(job,gzip_level=3):
    items,source,reg,index=job
    cache=BatchCache(gzip_level=gzip_level)
    completed,failed=[],[]
    for x in items:
        for attempt in range(2):
            try:
                completed.append(create_record((x,source,reg,index),cache))
                break
            except (OSError,ValueError,KeyError) as exc:
                if attempt==0 and isinstance(exc,OSError) and exc.errno in (
                        errno.EAGAIN,errno.ESTALE,errno.ETIMEDOUT,errno.EINTR):
                    time.sleep(.2)
                    cache.stats["retried"]=cache.stats.get("retried",0)+1
                    continue
                failed.append([*member_key(x),type(exc).__name__,str(exc)])
                break
    return completed,failed,cache.stats


def costs(computed):
    """Summed worker times only. Inherited rows do not count as new work."""
    metrics=Counter()
    labels=("source","export","motion","encode","elapsed","cpu")
    for _,pieces,packed,seconds in computed:
        require(len(seconds)==len(labels),"Bad timing fields")
        for key,n in zip(labels,seconds):
            metrics[key+"_worker_us"]+=round(n*1e6)
        metrics["component_bytes_before_sharing"]+=sum(len(v[-1]) for v in pieces)
        metrics["evidence_bytes_before_sharing"]+=sum(map(len,packed.values()))
    return metrics


def inherit(c,reader,items):
    """Reuse only explicitly requested identities in the very same scientific snapshot."""
    reused={}
    if reader is None:
        return reused
    with c:
        for item in items:
            key=member_key(item)
            row=reader.catalog.execute("select source,record from selected where pid=? and q=?",key).fetchone()
            if row is None:
                continue
            require(row[0]==scientific_id(item),"Incompatible identity under previous key")
            meta=json.loads(reader.read(row[1],"observation"))
            require(meta["identity"]==row[0],"Foreign record")
            hashes=[row[1],*meta["assets"].values(),*meta["evidence"].values()]
            for h in hashes:
                pack=reader.catalog.execute("select pack from location where hash=?",(h,)).fetchone()
                require(pack,"Incomplete parent snapshot")
                if pack[0] not in reader.seen:
                    reader.pack(pack[0])
                c.execute("insert or ignore into location values(?,?)",(h,pack[0]))
            reused[key]=row[1]
    return reused


def inspect(c,items,root,*,check_packs=True):
    require(c.execute("pragma integrity_check").fetchall()==[("ok",)],"Catalog integrity")
    by_key={member_key(x):x for x in items}
    seen=set()
    for pid,q,sid,trial,arm,layer,role,chem,flags,ref,stamp in c.execute("select * from selected"):
        row=by_key[pid,q]
        require([sid,trial,arm,layer,role,chem,flags]==[row[k] for k in
                ("sid","trial","arm","layer","role","chem","flags")] and stamp==scientific_id(row),
                "Version mismatch")
        seen.add((pid,q))
    require(seen==by_key.keys(),"Incomplete collection")
    require(not c.execute("""select 1 from selected s left join location l on l.hash=s.record
        where l.hash is null limit 1""").fetchone(),"Missing record")
    size=0
    packs=[r[0] for r in c.execute("select distinct pack from location")]
    for h in packs:
        path=object_path(root,h)
        size+=checked(path,h) if check_packs else path.stat().st_size
    return len(packs),size


def publish_version(args,items,config,begin,pair_index):
    root=args.root
    key=fingerprint(config)
    dst=root/(key+".json")
    part=root/(key+".building")
    log=root/(key+".issues.json")
    require(not dst.exists(),"Version already sealed")
    with ExitStack() as stack:
        parent=None
        if args.parent:
            parent=stack.enter_context(closing(Reader(root,root/(args.parent+".json"),args.parent_pin)))
            require(parent.meta["parameters"]["engine"]==config["engine"],"Different data or code")
        existing=part.exists()
        require(not part.is_symlink() and (not existing or part.stat().st_nlink==1),"Bad checkpoint")
        c=stack.enter_context(closing(sqlite3.connect(part)))
        if not existing:
            c.executescript(CATALOG)
            with c:
                c.execute("insert into config values(1,?)",(compact(config),))
        require(c.execute("select parameters from config where id=1").fetchone()==(compact(config),),
                "Wrong checkpoint")
        require(c.execute("pragma quick_check").fetchone()==("ok",),"Damaged checkpoint")
        for h, in c.execute("select distinct pack from location"):
            checked(object_path(root,h),h)
        done=dict(c.execute("select seq,hash from progress"))
        pool=stack.enter_context(ProcessPoolExecutor(args.jobs,mp_context=multiprocessing.get_context("spawn")))
        issues=[]
        added=0
        batches={}
        for group in group_jobs(items,min(args.group,args.shard)):
            if not batches or len(batch)+len(group)>args.shard:
                batch=[]
                batches[len(batches)]=batch
            batch.extend(group)
        pending={}
        for start,batch in batches.items():
            if start in done:
                require(done[start]==fingerprint(batch),"Stale batch")
                continue
            pending[start]=batch
        stream=iter(list(pending.items()))
        queued=[]
        while pending:
            # Scheduling involves physical size only, never alters the ledger or grouping.
            while len(queued)<min(len(pending),max(1, min(4,1024//args.shard))):
                if args.pause_after and len(queued)+added>=args.pause_after:
                    break
                start,batch=next(stream)
                reused=inherit(c,parent,batch)
                todo=[i for i in batch if member_key(i) not in reused]
                tasks=[pool.submit(compute,(chunk,args.source,args.register,pair_index),config["engine"]["gzip_level"])
                       for chunk in schedule(todo,args.source,args.group)]
                queued.append((start,batch,reused,tasks))
            start,batch,reused,tasks=queued.pop(0)
            del pending[start]
            stats=Counter(inherited=len(reused),computed=len(batch)-len(reused))
            computed=[]
            problems=[]
            for future in as_completed(tasks):
                data,failed,cost=future.result()
                computed.extend(data)
                problems.extend(failed)
                stats.update(cost)
            if problems:
                issues.append(dict(start=start,failures=problems))
                dump(log,dict(state="unsealed",key=key,issues=issues))
                continue
            computed.sort(key=lambda r:r[0]["trial"])
            stats.update(costs(computed))
            commit_batch(root,c,start,batch,computed,reused,stats)
            added+=1
            print("COMMIT",start,len(batch),dict(stats),round(time.monotonic()-begin,3),flush=True)
            if args.pause_after and added==args.pause_after:
                print("PAUSED",key,flush=True)
                return
        require(not issues,"Some partitions failed. Review issue file and resume the same version.")
        require(set(batches)=={r[0] for r in c.execute("select seq from progress")},
                "Incomplete batch checkpoint")
        # The mandatory final read below checks each whole pack before opening it.
        count,size=inspect(c,items,root,check_packs=False)
        totals=sum((Counter(json.loads(x)) for x, in c.execute("select stats from progress")),Counter())
        require(config["engine"]==engine(args),"Code changed")
        checked(args.panel,args.panel_sha)
        gate(args)
        temp=new_file(root)
        with closing(sqlite3.connect(temp)) as out:
            c.backup(out)
        catalog=publish(temp,root)
    metadata=dict(status="NATIVE_VOLUMES_1",parameters=config,index=catalog,
                  records=len(items),packs=count,pack_bytes=size,stats=dict(totals))
    # Never publish an unverified manifest. The scratch copy has no catalog key.
    pending=root/(key+".pending")
    dump(pending,metadata)
    from triplet_parallel import parallel_verify
    expected=[(v["sid"],*member_key(v),v["trial"],v["flags"]) for v in items]
    metadata["readback"]=parallel_verify(root,pending,digest(pending)[0],expected,
                                        min(args.jobs,32,max(1,len(items)//128)))
    require(config["engine"]==engine(args),"Code changed during verification")
    metadata.update(last_invocation_s=time.monotonic()-begin,resumed_shards=len(done))
    dump(dst,metadata)
    dst.chmod(0o400)
    pending.unlink()
    part.unlink()
    print("SEALED",dst.name,digest(dst)[0],metadata["stats"],flush=True)


def engine(args):
    return dict(inputs=args.pin_sha,runner=digest(__file__)[0],runtime=runtime(),
                gzip_level=getattr(args,"gzip_level",3))


def run(args):
    import fcntl
    begin=time.monotonic()
    require(bool(args.parent)==bool(args.parent_pin),"Both parent identifiers required")
    if args.parent:
        require(len(args.parent)==64 and set(args.parent)<=set("0123456789abcdef"),"Bad parent")
    items=roster(args.panel,args.panel_sha)
    require(1<=args.shard<=2048 and 1<=args.group<=32,"Invalid batch limits")
    require(args.pause_after is None or args.pause_after>0,"Bad checkpoint stop")
    pair_index=gate(args)
    config=dict(panel=args.panel_sha,engine=engine(args),shard=args.shard,group=args.group,
                parent=args.parent,parent_pin=args.parent_pin)
    root=args.root
    root.mkdir(mode=0o700,parents=True,exist_ok=True)
    (root/"objects").mkdir(exist_ok=True)
    require(not (root/"objects").is_symlink(),"Linked pack directory")
    with (root/"writer.lock").open("a") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        publish_version(args,items,config,begin,pair_index)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("panel","pins","source","register","closeout","root"):
        p.add_argument("--"+name,type=Path,required=True)
    for name in ("panel-sha","pin-sha"):
        p.add_argument("--"+name,required=True)
    p.add_argument("--jobs",type=int,choices=range(1,65),default=8)
    p.add_argument("--shard",type=int,default=256)
    p.add_argument("--group",type=int,default=4)
    p.add_argument("--gzip-level",type=int,choices=(3,6),default=3,
                   help="First-write native CIF compression, pinned for all shards and resumes")
    p.add_argument("--pause-after",type=int)
    p.add_argument("--parent")
    p.add_argument("--parent-pin")
    run(p.parse_args())
