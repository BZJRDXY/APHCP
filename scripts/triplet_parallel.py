"""One checksum pass per frozen object, followed by bounded volume reads."""
from concurrent.futures import ThreadPoolExecutor, ProcessPoolExecutor
from contextlib import closing
import multiprocessing as mp
from pathlib import Path
import time

from triplet_sources import checked, require
from triplet_volumes import Reader, object_path, file_key
from triplet_project import fingerprint


def authenticate(reader, jobs=4):
    """Marks are process-local capabilities. Never load them from checkpoint files."""
    pins = [v[0] for v in reader.catalog.execute('select distinct pack from location')]
    require(len(pins) == reader.meta["packs"], "Pack count changed")

    def check(pin):
        p = object_path(reader.root, pin)
        before = file_key(p)
        checked(p, pin)
        require(before == file_key(p), "Pack changed while checking")
        return pin, before

    with ThreadPoolExecutor(max_workers=jobs) as pool:
        marks = dict(pool.map(check, pins))
    reader.seen.update(marks)
    return marks


def read_bytes():
    try:
        return int(Path('/proc/self/io').read_text().split('read_bytes: ')[1].splitlines()[0])
    except (OSError, IndexError):
        return None


def initialize(root, manifest, pin, marks):
    global HANDLE, START
    START = (time.process_time(), read_bytes())
    HANDLE = Reader(root, manifest, pin)
    HANDLE.seen.update(marks)


def verify_chunk(chunk):
    import resource
    global START
    result = []
    for sid,pid,q,trial,flags in chunk:
        t = time.monotonic_ns()
        r, parts = HANDLE.get(sid,pid,q)
        require((trial,flags)==(r["trial"],r["flags"]), "Wrong trial or flags")
        # Reader validates each decompressed member. The record key also binds
        # every compressed evidence block in the exact projection.
        rec = HANDLE.catalog.execute("select record from selected where pid=? and q=?", (pid,q)).fetchone()
        sig = fingerprint([sid,pid,q,trial,flags,r["motion"],r["scope"],r["assets"],rec[0]])
        result.append((trial,sig,time.monotonic_ns()-t))
    now = time.process_time(), read_bytes()
    cpu = now[0]-START[0]
    io = None if now[1] is None or START[1] is None else now[1]-START[1]
    START = now
    return result,cpu,io,resource.getrusage(resource.RUSAGE_SELF).ru_maxrss


def parallel_verify(root, manifest, pin, expected, jobs=8, randomized=None):
    """Exact key set required. Report explicit startup, checksum and reader costs."""
    import random
    start = time.monotonic()
    require(1 <= jobs <= 64, "Invalid jobs")
    with closing(Reader(root,manifest,pin)) as reader:
        require(reader.meta['records']==len(expected)>0, "Record count")
        marks = authenticate(reader, min(jobs,8))
        rows = reader.catalog.execute("""select sid,pid,q,trial,flags from selected
            join location on hash=record order by pack,trial""").fetchall()
        require(len(rows)==len(expected) and sorted(rows)==sorted(expected), "Different selection")
    if randomized is not None:
        random.Random(randomized).shuffle(rows)
    pre = time.monotonic()
    chunks = [rows[i:i+64] for i in range(0,len(rows),64)]
    reports=[]
    with ProcessPoolExecutor(jobs, mp_context=mp.get_context('spawn'),
            initializer=initialize, initargs=(root,manifest,pin,marks)) as pool:
        reports.extend(pool.map(verify_chunk,chunks))
    results = sorted(v for group,*_ in reports for v in group)
    require(len({r[0] for r in results}) == len(expected), "Missing or repeated row")
    times=sorted(ns/1e6 for _,_,ns in results)
    for h,mark in marks.items():
        require(file_key(object_path(root,h))==mark, "Changed volume")
    checked(manifest,pin)
    checked(object_path(root,reader.meta["index"]),reader.meta["index"])
    return dict(records=len(results),jobs=jobs,digest=fingerprint([(t,s)for t,s,_ in results]),
                wall_s=time.monotonic()-start,preflight_s=pre-start,
                worker_cpu_s=sum(v[1]for v in reports),
                worker_disk_bytes=sum(v[2]for v in reports) if all(v[2] is not None for v in reports) else None,
                peak_worker_kib=max(v[3]for v in reports),pack_count=len(marks),
                p50_ms=times[len(times)//2],p95_ms=times[(95*len(times)-1)//100])
