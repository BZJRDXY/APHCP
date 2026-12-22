"""Independent audit of APHCP mmCIF triplets, coordinates, topology evidence and masks."""
import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from contextlib import closing
from functools import lru_cache
import gzip
import hashlib
import json
import multiprocessing
from pathlib import Path
import sqlite3
import time

import gemmi
import numpy as np

from triplet_project import fingerprint
from triplet_sources import checked, dump, readonly, require
from verify_triplet_motion import (audit_edge, check_positions, contact_check, errors,
                                   operators, raw_receptor, atom_source, unpack,
                                   verify_decision, verify_placement)


def read_blob(db, key):
    obj=db.execute("select bytes,atoms,payload from asset where sha=?",(key,)).fetchone()
    require(obj is not None,"Missing structural asset")
    data=gzip.decompress(obj[2])
    require(len(data)==obj[0] and hashlib.sha256(data).hexdigest()==key,"Bad structural digest")
    return data,obj[1]


def check_piece(db,key,role,pdb,pin,assembly,model,original,copies,target=None):
    data,size=read_blob(db,key)
    block=gemmi.cif.read_string(data).sole_block()
    source=block.get_mmcif_category("_aphcp_source.")
    require(gemmi.cif.as_string(block.find_value("_entry.id"))==pdb and
            [source[k][0] for k in ("source_sha256","role","assembly","model")]==
            [pin,role,assembly,str(model)],"Source or role mismatch")
    st=gemmi.make_structure_from_block(block)
    require(len(st)==1 and st[0].num==model and st[0].count_atom_sites()==size,"Unusable structure")
    block0,_,raw,_,_,_,quality=original
    ops=operators(block0,assembly)
    auth={i:(ch,n,ins) for i,ch,n,ins in block0.find(
        ["_atom_site.id","_atom_site.auth_asym_id","_atom_site.auth_seq_id","_atom_site.pdbx_PDB_ins_code"])}
    serials=defaultdict(set)
    for serial,(label,*_) in raw.items():
        serials[label].add(serial)
    keys={(inst,j) for inst in copies for j in serials[inst.partition(".")[2]]}
    if target:
        members=target["members"]
        wanted={(members[a[0]]["identity"][0],a[4]):a[0] for a in target["atoms"]}
        require(wanted.keys()<=keys and len(wanted)==len(target["xyz"])==len(target["atoms"]),
                "Target atom membership")
        keys=set(wanted)
    rows=block.find_mmcif_category("_atom_site.")
    ids=block.find_mmcif_category("_aphcp_atom.")
    require(len(rows)==size==len(ids)==len(keys),"Atom count")
    a,b=[],[]
    for i,(row,orig) in enumerate(zip(rows,ids),1):
        require(int(row[1])==i==int(orig[0]),"Crosswalk ID")
        inst=gemmi.cif.as_string(row[6])
        serial=int(orig[1])
        atom_key=(inst,serial)
        require(atom_key in keys,"Duplicate or extraneous atom")
        keys.remove(atom_key)
        member=str(wanted[atom_key]) if target else "."
        op,r,t=ops[inst]
        lab,num,comp,name,alt,xyz=raw[serial]
        elem,occ=quality[serial]
        author,no,ins=auth[orig[1]]
        require(gemmi.cif.as_string(author)==gemmi.cif.as_string(orig[3]) and
                gemmi.cif.as_string(row[16])==gemmi.cif.as_string(no) and
                gemmi.cif.as_string(row[9])==gemmi.cif.as_string(ins),"Author position changed")
        require((lab,op,member)==(gemmi.cif.as_string(orig[2]),gemmi.cif.as_string(orig[4]),orig[5]) and
                lab==inst.partition(".")[2] and gemmi.cif.as_string(row[18])==inst and
                (row[2],gemmi.cif.as_string(row[3]),row[4],gemmi.cif.as_string(row[5]),row[8])==
                (elem,name,alt,comp,str(num) if num is not None else ".") and
                abs(float(row[13])-occ)<1e-6,"Changed atom identity or occupancy")
        a.append(r@xyz+t)
        b.append([float(row[10]),float(row[11]),float(row[12])])
    delta=float(np.max(np.abs(np.asarray(a)-np.asarray(b))))
    require(not keys and delta<1e-6,"Coordinate mismatch")
    return size,delta


@lru_cache(1)
def opened(path,base,register):
    db,c,ch,m=map(readonly,[path,base,register/"chains.sqlite",register/"mapping.sqlite"])
    db.row_factory=c.row_factory=sqlite3.Row
    return db,c,ch,m


def audit_one(task):
    path,base,register,row=task
    db,c,ch,m=opened(path,base,register)
    item=db.execute("select * from sample where trial=?",(row["trial"],)).fetchone()
    require(item and all(item[k]==row[k] for k in ("sid","trial","pid","qualified_no","arm","layer","role","flags"))
            and item["scope"]=="STAGED_STRUCTURAL_ONLY" and item["chemistry"]==row["chem"],"Sample key")
    evidence={k:unpack(b) for k,b in db.execute("select kind,payload from evidence where trial=?",(row["trial"],))}
    r=evidence["source"]
    require(r==dict(c.execute("select * from candidates where pid=? and qualified_no=?",
                              (row["pid"],row["qualified_no"])).fetchone()),"Source catalog mismatch")
    checked(r["receipt"],r["receipt_sha"])
    rec=json.loads(Path(r["receipt"]).read_bytes())["records"][r["record_no"]]
    ident=json.loads(r["holo_identity"])
    require(rec["holo_identity"]==ident and rec["apo_observation"]==json.loads(r["observation"]) and
            rec["holo_target_members"]==evidence["original_members"],"Source instance")
    target=evidence["target"]
    require(ident["target_residue_instances"]==[t["identity"] for t in target["members"]],"Target scope")
    # Source and selected member order can differ. Always bind by instance and author identity.
    by={tuple(v["identity"][k] for k in (0,4,5,6)):i for i,v in enumerate(target["members"])}
    expected={(by[t["instance"],t["author_chain"],str(t["author_seq"]),t["component"]],a["name"],a["altloc"] or ""):a
              for t in rec["holo_target_members"] for a in t["observed_heavy_atoms"]}
    for tag,xyz in zip(target["atoms"],target["xyz"]):
        original=expected.pop(tuple(tag[:3]))
        require(np.linalg.norm(np.asarray(xyz)-original["xyz"])<.001 and
                original["element"].upper()==tag[3],"Target pose")
    require(not expected,"Incomplete pose")
    counts,delta=Counter(),Counter()
    error=errors(delta)
    hm=ident["model_scope"][0]
    hsrc=atom_source(r["holo_path"],r["holo_sha"],hm)
    chemistry=evidence["chemistry"]
    comps={m["identity"][6] for m in target["members"]}
    for tag in ("chem_comp","chem_comp_atom","chem_comp_bond"):
        category=hsrc[0].get_mmcif_category("_"+tag+".")
        entries=[dict(zip(category,v)) for v in zip(*category.values())]
        field="id" if tag=="chem_comp" else "comp_id"
        require([r for r in entries if r[field] in comps]==chemistry["components"].get(tag,[]),
                "Chemistry table mismatch")
    checked(r["source_mapping"],r["source_mapping_sha"])
    require(chemistry["links"]==json.loads(Path(r["source_mapping"]).read_bytes())["artifact"]["connections"],
            "Source link mismatch")
    hcopies=[b[0] for b in ident["binding_instances"]]
    def piece(role,src,side,asm,num,copies,t=None):
        n,d=check_piece(db,item[role],role,r[side+"_pdb"],r[side+"_sha"],asm,num,src,copies,t)
        counts[role+"_atoms"]=n
        delta["component_A"]=max(delta["component_A"],d)
    piece("holo",hsrc,"holo",ident["assembly"],hm,hcopies)
    piece("ligand",hsrc,"holo",ident["assembly"],hm,{i[0] for i in ident["target_residue_instances"]},target)
    asrc=atom_source(r["apo_path"],r["apo_sha"],r["apo_model"])
    piece("apo",asrc,"apo",r["apo_assembly"],r["apo_model"],json.loads(r["apo_chains"]))
    if row["flags"]&255:
        require(item["motion"]=="limited" and "restriction" in evidence and "HA" not in evidence,
                "Unauthorized full measurement")
        counts["limited"]+=1
    else:
        require(item["motion"]=="measured","Missing measurement")
        hs,aps=evidence["holo_state"],evidence["apo_state"]
        require(dict(json.loads(r["correspondence"]))=={k:v["instance"] for k,v in aps["chains"].items()},
                "Copy assignment")
        layout=evidence["layout"]
        pocket=np.zeros(len(layout["names"]),bool)
        pocket[layout["pocket"]]=True
        states=[]
        for side,src,asm,state,table,idfield in [
                ("H",hsrc,ident["assembly"],hs,"holo","sid"),
                ("A",asrc,r["apo_assembly"],aps,"pair","pid")]:
            eid=c.execute(f"select exp_id from {table} where {idfield}=?",(row[idfield],)).fetchone()[0]
            raw=(operators(src[0],asm),*src[1:4])
            states.append(check_positions(layout,state,raw,hs,m,ch,counts,error,eid,src[5:]))
        x,y=states
        fixed=np.isfinite(x).all(1)&np.isfinite(y).all(1)
        ha=evidence["HA"]
        require((ha["source"],ha["target"])==("H",str(row["pid"])+"."+str(row["qualified_no"])),
                "Direction")
        audit_edge(ha,x,y,fixed,pocket,counts,error)
        contact_check(dict(target=target),aps,ha,raw,error,counts)
        verify_placement(evidence["placement"],x,y,np.array(target["xyz"]),pocket,error,raw_receptor(raw,aps,asrc[4]))
        verify_decision(evidence["guard_HA"],ha)
        counts["measured"]+=1
    return counts,delta


def run(args):
    start=time.time()
    checked(args.seal,args.seal_sha)
    seal=json.loads(args.seal.read_bytes())
    checked(args.database,seal["sha256"])
    with closing(readonly(args.database)) as db:
        cfg=json.loads(db.execute("select value from metadata where key='config'").fetchone()[0])
        require(fingerprint(cfg)==seal["config"],"Config")
        checked(args.panel,cfg["panel"])
        require(db.execute("pragma integrity_check").fetchall()==[("ok",)] and
                not db.execute("pragma foreign_key_check").fetchall(),"Integrity")
    items=[json.loads(v) for v in args.panel.read_bytes().splitlines()]
    require(len(items)==seal["trials"] and not args.report.exists(),"Report identity")
    total,eps=Counter(),Counter()
    with ProcessPoolExecutor(args.jobs,mp_context=multiprocessing.get_context("spawn")) as pool:
        jobs={pool.submit(audit_one,(args.database,args.source,args.register,v)):v["trial"] for v in items}
        from concurrent.futures import as_completed
        errors_at=[]
        for future in as_completed(jobs):
            try:
                counts,delta=future.result()
            except (NameError,ImportError,sqlite3.DatabaseError):
                raise
            except Exception as exc:
                print("FAILED",jobs[future],repr(exc),flush=True)
                errors_at.append(jobs[future])
                continue
            total.update(counts)
            for k,v in delta.items():
                eps[k]=max(eps[k],v)
    require(not errors_at,f"Failed audit trials {sorted(errors_at)}")
    checked(args.database,seal["sha256"])
    result=dict(counts=dict(total),maximum_error=dict(eps),seal=args.seal_sha,
                database=seal["sha256"],trials=len(items),seconds=time.time()-start)
    dump(args.report,result)
    print(result)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("database","panel","report","seal","register","source"):
        p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--seal-sha",required=True)
    p.add_argument("--jobs",type=int,choices=range(1,65),default=8)
    run(p.parse_args())
