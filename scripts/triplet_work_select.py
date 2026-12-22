"""Prepare an explicit subset from an audited work ledger. Never start production."""
import argparse
from contextlib import closing
import json
import os
import sqlite3
from pathlib import Path

from triplet_project import compact
from triplet_sources import checked, digest, dump, readonly, require


def select(c,shard,mode):
    predicate={"lead":"t.lead=1","remaining":"t.lead=0 and t.mode='primary'",
               "image":"t.mode='image'","restricted":"t.lead=0 and t.mode='restricted'"}[mode]
    query=f"""select t.*,e.pdb apo,holo_e.pdb pdb from tasks t join src.pair p on p.pid=t.pid
      join src.experiment e on e.eid=p.exp_id join src.holo h on h.hid=t.hid
      join src.experiment holo_e on holo_e.eid=h.exp_id
      where t.shard=? and {predicate} order by t.hid,p.exp_id,t.pid,t.qualified_no"""
    for i,row in enumerate(c.execute(query,(shard,)),1):
        yield dict(row,trial=i,arm=mode)


def export(args):
    checked(args.receipt,args.receipt_sha)
    proof=json.loads(args.receipt.read_bytes())
    require(proof["status"]=="INDEX_ONLY","Unrecognized work ledger")
    checked(args.ledger,proof["sha256"])
    checked(args.pins,proof["inputs"])
    checked(args.source,json.loads(args.pins.read_bytes())[str(args.source)])
    parts=dict((i,values) for i,*values in proof["metrics"]["shards"])
    require(args.shard in parts,"Unknown shard")
    receipt=args.out.with_suffix(".selection.json")
    require(not receipt.exists() and not args.out.exists(),"Use a new destination")
    with closing(readonly(args.ledger)) as c:
        c.row_factory=sqlite3.Row
        c.execute("attach ? as src",(args.source.absolute().as_uri()+"?mode=ro&immutable=1",))
        rows=list(select(c,args.shard,args.mode))
    require(rows,"No work in this selection")
    if args.mode=="lead":
        require(len(rows)==len({r["sid"] for r in rows})==parts[args.shard][0],"Wrong coverage")
    with args.out.open("xb") as out:
        for r in rows:
            out.write((compact(r)+"\n").encode())
        out.flush()
        os.fsync(out.fileno())
    dump(receipt,dict(shard=args.shard,mode=args.mode,ledger=proof["sha256"],
                      rows=len(rows),panel_sha=digest(args.out)[0]))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("ledger","receipt","pins","source","out"):
        p.add_argument("--"+name,type=Path,required=True)
    p.add_argument("--receipt-sha",required=True)
    p.add_argument("--shard",type=int,required=True)
    p.add_argument("--mode",choices=("lead","remaining","image","restricted"),required=True)
    export(p.parse_args())
