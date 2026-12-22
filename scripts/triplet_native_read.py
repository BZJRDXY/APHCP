"""Read a specific frozen experimental observation. No automatic alternate substitution."""
import argparse
from contextlib import closing
import json
from pathlib import Path
import zlib

from triplet_sources import checked, readonly, require
from triplet_project import fingerprint
from verify_triplet_native import read_blob


def open_snapshot(database, seal, seal_pin):
    checked(seal,seal_pin)
    result=json.loads(seal.read_bytes())
    checked(database,result["sha256"])
    db=readonly(database)
    try:
        cfg=json.loads(db.execute("select value from metadata where key='config'").fetchone()[0])
        require(fingerprint(cfg)==result["config"] and cfg["format"]=="aphcp-native-1","Wrong snapshot")
    except Exception:
        db.close()
        raise
    return db


def get(db,sid,pid,q):
    row=db.execute("select trial,holo,apo,ligand,motion,flags,scope from sample "
                   "where sid=? and pid=? and qualified_no=?",(sid,pid,q)).fetchone()
    require(row is not None,"No frozen observation with that exact key")
    trial,h,a,l,status,flags,scope=row
    evidence={k:json.loads(zlib.decompress(b)) for k,b in db.execute(
        "select kind,payload from evidence where trial=?",(trial,))}
    r=evidence["source"]
    require((r["sid"],r["pid"],r["qualified_no"],r["structural_use"])==(sid,pid,q,scope)
            and scope=="STAGED_STRUCTURAL_ONLY","Source mismatch")
    require(evidence["register"]["flags"]==flags and (not flags&255)==("HA" in evidence)
            and (status=="measured")==("HA" in evidence),"Changed restrictions")
    parts={}
    for name,key in zip(("holo","apo","ligand"),(h,a,l)):
        parts[name]=read_blob(db,key)[0]
    return dict(trial=trial,sid=sid,pid=pid,qualified_no=q,scope=scope,motion=status,
                flags=flags,assets=dict(holo=h,apo=a,ligand=l),evidence=evidence),parts


def export(record,parts,out):
    out.mkdir(exist_ok=False)
    for k in ("holo","apo","ligand"):
        (out/(k+".cif")).write_bytes(parts[k])
    (out/"record.json").write_text(json.dumps(record,ensure_ascii=False,allow_nan=False),
                                   encoding="utf-8")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("database",type=Path)
    p.add_argument("seal",type=Path)
    p.add_argument("seal_pin")
    p.add_argument("sid")
    p.add_argument("pid",type=int)
    p.add_argument("qualified_no",type=int)
    p.add_argument("--export",type=Path)
    args=p.parse_args()
    with closing(open_snapshot(args.database,args.seal,args.seal_pin)) as c:
        result,parts=get(c,args.sid,args.pid,args.qualified_no)
    if args.export:
        export(result,parts,args.export)
    print(json.dumps({k:v for k,v in result.items() if k!="evidence"}))
