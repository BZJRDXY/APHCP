"""Index a single frozen coverage plan, never append or select another copy."""
import argparse
from collections import Counter
from contextlib import closing
import json
import os
from pathlib import Path
import sqlite3
import tempfile
import zlib

from aphcp_coverage import FORMAT, SCHEMA, local, reconcile
from run_triplet_science import FIELDS, open_sidecar, validate_batches
from triplet_parallel import authenticate
from triplet_project import fingerprint
from triplet_sources import checked, digest, dump, require
from triplet_volumes import Reader, scientific_id


def batch_rows(folder, info, plan):
    name=folder.name
    panel=local(folder,"panel.jsonl")
    checked(panel,plan["sha"])
    rows=list(map(json.loads,panel.read_bytes().splitlines()))
    require(len(rows)==plan["count"]==info["counts"]["rows"],"Panel size")
    expected=[(i,x["sid"],x["pid"],x["qualified_no"],x["flags"],
               "limited" if x["flags"]&255 else "measured") for i,x in enumerate(rows,1)]
    manifest=local(folder,info["native"])
    require(manifest.parent==local(folder,"volumes"),"Manifest path")
    out=[]
    with closing(Reader(manifest.parent,manifest,info["native_pin"])) as r:
        authenticate(r)
        require(r.meta["index"]==info["catalog"] and r.meta["parameters"]["panel"]==plan["sha"]
                and r.meta["records"]==len(rows) and not r.meta["parameters"]["parent"],"Native snapshot")
        require(r.catalog.execute("select count(*) from selected").fetchone()[0]==len(rows),"Extra observations")
        side=local(folder,"science")
        with closing(open_sidecar(side,info["annotation"],info["catalog"])) as ann:
            cfg=json.loads((side/"summary.json").read_bytes())["config"]
            require(cfg["context"] and cfg["seal_sha"]==info["native_pin"]
                    and validate_batches(ann,expected,cfg["batch"])==len(rows),"Sidecar snapshot")
            it=r.catalog.execute("select trial,sid,pid,q,flags,source,record from selected order by trial")
            labels=ann.execute("""select a.trial,a.payload,b.payload from annotation a
                                  left join adjacency b using(trial) order by a.trial""")
            for row,expect,selected,label in zip(rows,expected,it,labels,strict=True):
                t,s,p,q,flags,mode=expect
                require(selected[:5]==expect[:5] and selected[5]==scientific_id(row)
                        and t==label[0]==row["trial"] and row["batch"]==name,"Mismatched local reference")
                body=json.loads(r.read(selected[6],"observation"))
                require(body["identity"]==selected[5],"Changed identity")
                source=json.loads(zlib.decompress(r.read(body["evidence"]["source"],"evidence")))
                a=json.loads(zlib.decompress(label[1]))
                z=None if label[2] is None else json.loads(zlib.decompress(label[2]))
                require(a["key"]==list(expect[:4]) and a["assets"]==body["assets"]
                        and a["motion"]==mode and a["flags"]==flags
                        and (z is not None)==(row["layer"]=="complex_peptide")
                        and ("context" in a)==(mode=="measured")
                        and all(source[k]==row[k] for k in ("sid","pid","qualified_no","record_no",
                                                            "role","layer","aid","mid","cid")),
                        "Evidence key, use or role mismatch")
                sig=fingerprint([(s,p,q),selected[6],a,z])
                out.append((row["global_no"],s,p,q,row["hid"],row["shard"],name,t,flags,
                            row["layer"],row["role"],row["record_no"],source["receipt_sha"],
                            source["holo_sha"],source["apo_sha"],a["assets"]["holo"],
                            a["assets"]["apo"],a["assets"]["ligand"],sig))
    require(fingerprint(out)==info["content"],"Disagreement with full readback")
    return out


def build(root, proof, proof_sha, work):
    root=Path(root).resolve(strict=True)
    checked(proof,proof_sha)
    info=json.loads(Path(proof).read_bytes())
    f=local(root,"freeze.json")
    checked(f,info["freeze"])
    plan=json.loads(f.read_bytes())
    require(set(plan["batches"])==set(info["batches"]),"Incomplete batch inventory")
    index=root/"coverage.sqlite"
    receipt=root/"coverage.json"
    require(not index.exists() and not receipt.exists(),"Use a new snapshot")
    totals=Counter()
    with tempfile.TemporaryDirectory(dir=root) as tmp:
        fn=Path(tmp)/"building"
        with closing(sqlite3.connect(fn)) as db:
            db.execute("pragma foreign_keys=on")
            db.executescript(SCHEMA)
            for name,p in plan["batches"].items():
                meta=info["batches"][name]
                values=batch_rows(local(root,name),meta,p)
                with db:
                    db.execute("insert into batch values(?,?,?,?,?,?)",
                               (name,p["sha"],meta["native"],meta["native_pin"],meta["annotation"],len(values)))
                    db.executemany("insert into lead values("+",".join(["?"]*19)+")",values)
                totals.update(meta["counts"])
            n=reconcile(db,work,plan["work"])
            require(n==totals["rows"] and db.execute("pragma integrity_check").fetchall()==[("ok",)],
                    "Coverage integrity")
        with fn.open("rb") as fh:
            os.fsync(fh.fileno())
        fn.chmod(0o400)
        os.link(fn,index)
    meta=dict(format=FORMAT,scope="STAGED_STRUCTURAL_ONLY",freeze=info["freeze"],
              index=digest(index)[0],proof=proof_sha,counts=dict(totals),batches=len(plan["batches"]))
    dump(receipt,meta)
    return digest(receipt)[0]


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for key in ("root","proof","work"):
        parser.add_argument("--"+key,type=Path,required=True)
    parser.add_argument("--proof-sha",required=True)
    print(build(**vars(parser.parse_args())))
