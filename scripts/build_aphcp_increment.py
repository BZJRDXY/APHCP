"""Build a separately mountable supplement; never change a parent catalog or order."""
import argparse
from collections import Counter
from contextlib import closing
from itertools import combinations
import json
import os
from pathlib import Path
import sqlite3
import tempfile
import zlib

from aphcp_coverage import Coverage, local
from aphcp_observations import FORMAT, Native, signature
from triplet_project import compact, fingerprint
from triplet_sources import checked, digest, dump, require
from triplet_witness import witness_keys

SCHEMA = """
create table snapshot(base text not null,version text not null);
create table observation(
 oid integer primary key,version text not null,sid text not null,pid integer not null,
 q integer not null,ord integer not null,trial integer not null,arm text not null,
 record_no integer not null,layer text not null,role text not null,flags integer not null,
 decision text not null,issue integer not null,reg text not null,risk text not null,
 sig text not null, unique(sid,ord), unique(version,sid,pid,q), unique(pid,q));
create index by_decision on observation(decision,issue);
create table pocket(oid integer references observation,side text,pdb text,revision text,
 sha text,assembly text,model integer,copy text,label_seq integer,author text,component text,
 primary key(oid,side,copy,label_seq)) without rowid;
create index by_copy on pocket(side,pdb,assembly,model,copy,label_seq);
create index by_digest on pocket(sha);
create table comparison(sid text primary key,payload blob not null);
"""


def validate(effect, expected):
    keys = [tuple(x["key"]) for x in effect["rows"]]
    require(keys == expected and len(set(keys)) == len(keys) and
            all(k[0]==effect["sid"] for k in keys), "Wrong observations or order")
    wanted = set(combinations(range(len(keys)),2))
    for edge in effect["edges"]:
        i,j = edge["i"],edge["j"]
        require((i,j) in wanted and tuple(edge["source"])==keys[i] and
                tuple(edge["target"])==keys[j], "Wrong edge orientation")
        wanted.remove((i,j))
    require(not wanted, "Missing direct comparisons")


def add(db, version, item, ordinal, result):
    rec, _, a, links = result
    sig = signature(rec, a, links)
    ev = rec["evidence"]
    src = ev["source"]
    key = [rec[k] for k in ("sid","pid","qualified_no")]
    g = ev["guard_HA"]
    issues = a["registration"]["issues"]
    risk = a["context"]["risks"]
    require(item["key"]==key and item["reg"]==issues and item["risk"]==risk
            and rec["flags"]==item["flags"] and item["trial"]==rec["trial"]
            and all(item[k]==g[k] for k in ("decision","keep","uncertain"))
            and item["strict"]==[list(x) for x in sorted(witness_keys(g))], "Changed evidence")
    oid = db.execute("insert into observation values(null,"+",".join(["?"]*16)+")",
                     (version,*key,ordinal,rec["trial"],item["arm"],src["record_no"],
                      src["layer"],src["role"],rec["flags"],g["decision"],int(bool(issues)),
                      compact(issues),compact(risk),sig)).lastrowid
    chains = a["assignment"]
    h = json.loads(src["holo_identity"])
    for left,n,auth,comp,right,m,other,alt in json.loads(src["mapped_site"]):
        if left is None and right is None and len(chains)==1:
            (left,right), = chains.items()
        require(chains[left]==right,"Mismatched pocket mapping")
        for tag,assembly,model,copy,seq,author,res in (
            ("holo",h["assembly"],h["model_scope"][0],left,n,auth,comp),
            ("apo",src["apo_assembly"],src["apo_model"],right,m,other,alt)):
            db.execute("insert into pocket values(?,?,?,?,?,?,?,?,?,?,?)",
                       (oid,tag,src[tag+"_pdb"],src[tag+"_revision"],src[tag+"_sha"],
                        assembly,model,copy,seq,author,res))
    return src,rec["assets"]


def build(folder, baseline, pin):
    folder = Path(folder).resolve(strict=True)
    f = local(folder,"inputs.json")
    checked(f,pin)
    inputs = json.loads(f.read_bytes())
    parent, version = inputs["base"],fingerprint(inputs)
    for name,k in (("sites.jsonl","sites"),("panel.jsonl","panel"),("effects.jsonl","effects")):
        checked(local(folder,name),inputs[k])
    out = folder/"observations.sqlite"
    seal = folder/"increment.json"
    require(not out.exists() and not seal.exists(),"Existing observation increment")
    panels = [json.loads(x) for x in (folder/"panel.jsonl").read_bytes().splitlines()]
    sites = [json.loads(x) for x in (folder/"sites.jsonl").read_bytes().splitlines()]
    effects = [json.loads(x) for x in (folder/"effects.jsonl").read_bytes().splitlines()]
    require(len(sites)==len(effects)==len({v["sid"] for v in sites})>0,"Duplicate or missing site")
    requests = [(x["sid"],x["pid"],x["qualified_no"]) for x in panels]
    require([x["trial"] for x in panels]==list(range(1,len(panels)+1)) and
            len(set(requests))==len(panels)>0,"Invalid increment roster")
    coverage = Counter()
    with tempfile.TemporaryDirectory(dir=folder) as tmp:
        fn = Path(tmp)/"stage"
        with closing(Coverage(baseline,parent)) as base, closing(Native(folder,inputs)) as inc, \
             closing(sqlite3.connect(fn)) as db:
            db.execute("pragma foreign_keys=on")
            db.executescript(SCHEMA)
            db.execute("insert into snapshot values(?,?)",(parent,version))
            batches = dict(base.db.execute("select sid,batch from lead"))
            ordered = sorted(zip(sites,effects),key=lambda pair:batches[pair[0]["sid"]])
            require(requests==[tuple(t["key"]) for x in sites for t in x["chosen"]]
                    ==inc.reader.catalog.execute("select sid,pid,q from selected order by trial").fetchall()
                    ==inc.labels.execute("select sid,pid,qualified_no from annotation order by trial").fetchall(),
                    "Increment request mismatch")
            for x,e in ordered:
                sid=x["sid"]
                lead=x["lead"]
                expected=[(sid,lead["pid"],lead["qualified_no"])] + [tuple(t["key"]) for t in x["chosen"]]
                validate(e,expected)
                require(e["stratum"]==x["stratum"] and len(expected)>1, "Wrong stratum")
                exps,pdbs=set(),set()
                for index,(row,key) in enumerate(zip(e["rows"],expected)):
                    if index==0:
                        result=base.get(sid,expected=key)
                        reference=lead
                        require(row["arm"]=="lead" and row["batch"]==batches[sid],"Wrong base")
                    else:
                        t=x["chosen"][index-1]
                        require(1<=t["trial"]<=len(requests) and requests[t["trial"]-1]==key
                                and t["trial"]==row["trial"] and index==t["order"]
                                and row["arm"]==t["arm"] and row["batch"]=="delta","Wrong supplement")
                        reference=panels[t["trial"]-1]
                        result=inc.get(key)
                    require(result[0]["motion"]=="measured" and not (result[0]["flags"]&255),
                            "Restricted row in a measured comparison")
                    src,assets=add(db, version if index else parent, row, index, result)
                    require(src["apo_sha"]==reference["sha"] and src["apo_pdb"]==reference["apo"]
                            and src["apo_revision"]==reference["rev"] and result[0]["flags"]==reference["flags"]
                            and all(src[k]==reference[k] for k in ("role","record_no","layer","cid","aid","mid")),
                            "Experiment or mapping changed")
                    descriptor=(src["holo_sha"],src["holo_identity"],src["target_evidence_sha"],
                                assets["holo"],assets["ligand"])
                    if not index:
                        target=descriptor
                    require(descriptor==target and src["apo_sha"] not in exps and src["apo_pdb"] not in pdbs,
                            "Target changed or same experiment repeated")
                    exps.add(src["apo_sha"])
                    pdbs.add(src["apo_pdb"])
                    coverage["added" if index else "base"]+=1
                coverage["edges"]+=len(e["edges"])
                db.execute("insert into comparison values(?,?)",(sid,zlib.compress(compact(e).encode(),6)))
            db.commit()
            require(db.execute("pragma integrity_check").fetchall()==[("ok",)] and
                    not db.execute("pragma foreign_key_check").fetchone() and
                    coverage["base"]==len(sites) and coverage["added"]==len(panels),"Index coverage")
        checked(f,pin)
        fn.chmod(0o400)
        os.link(fn,out)
    dump(seal,dict(format=FORMAT,inputs=inputs,version=version,base=parent,
                   index=digest(out)[0],counts=dict(coverage)))
    return digest(seal)[0]


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder",type=Path)
    p.add_argument("baseline",type=Path)
    p.add_argument("pin")
    print(build(**vars(p.parse_args())))
