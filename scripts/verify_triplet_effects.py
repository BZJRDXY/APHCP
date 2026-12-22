"""Score frozen direct comparisons against an independent chi1 witness and report uncertainty.

Run after verify_triplet_motion has checked atoms and projected target coordinates against
the experimental sources. This program uses Gemmi torsions and QCP rather than importing
the measurement algorithm. It makes no decision to discard a conformation.
"""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from contextlib import closing
import hashlib
import json
import math
import multiprocessing
from pathlib import Path

import gemmi
import numpy as np
from scipy.spatial.distance import cdist

from triplet_sources import checked, digest, dump, readonly, require
from verify_triplet_motion import selection, unpack


# Independent names for chemistry where an unambiguous first torsion AND
# at least one invariant distal atom can be checked.
DISTAL = {
    "ARG":"CG CD NE CZ NH1 NH2", "ASN":"CG OD1 ND2", "ASP":"CG OD1 OD2",
    "CYS":"SG", "GLN":"CG CD OE1 NE2", "GLU":"CG CD OE1 OE2",
    "HIS":"CG ND1 CD2 CE1 NE2", "ILE":"CG1 CG2 CD1", "LYS":"CG CD CE NZ",
    "MET":"CG SD CE", "PHE":"CG CD1 CD2 CE1 CE2 CZ", "PRO":"CG CD",
    "SER":"OG", "THR":"OG1 CG2", "TRP":"CG CD1 CD2 NE1 CE2 CE3 CZ2 CZ3 CH2",
    "TYR":"CG CD1 CD2 CE1 CE2 CZ OH",
}
OMIT = {"ARG":"NH1 NH2","ASP":"OD1 OD2","GLU":"OE1 OE2",
        "PHE":"CD1 CD2 CE1 CE2","TYR":"CD1 CD2 CE1 CE2"}
BACK = ("N","CA","C")


def reference_state(state, points):
    if points is None:
        return {}
    view = {}
    for key,res in state["pocket"].items():
        name = res["comp"]
        if name not in DISTAL or any(a[3] or a[4]<.5 for a in res["atoms"]):
            continue
        atoms = {a[1]:a[-1] for a in res["atoms"]}
        nodes = DISTAL[name].split()
        if len(atoms)!=len(res["atoms"]) or not all(k in atoms for k in [*BACK,"O","CB",*nodes]):
            continue
        chi = math.degrees(gemmi.calculate_dihedral(*(
            gemmi.Position(*atoms[k]) for k in ("N","CA","CB",nodes[0]))))
        if not math.isfinite(chi):
            continue
        keep = [k for k in nodes if k not in OMIT.get(name,"").split()]
        tips = np.asarray([atoms[k] for k in keep])
        dist = np.asarray([cdist(tips,pts).min(1) for pts in points])
        view[key] = (name,chi,[gemmi.Position(*atoms[k]) for k in BACK],
                     keep,tips,dist.min(0),dist.max(0))
    return view


def witnesses(left,right):
    found = {}
    for pos in left.keys() & right.keys():
        comp,u,src,keys,x,lo,hi = left[pos]
        other,v,dst,_,y,a,b = right[pos]
        delta = abs((v-u+180)%360-180)
        if comp!=other or delta<=60+1e-5:
            continue
        effect = ((hi<4-1e-6)&(a-hi>1.5+1e-6)) | ((b<4-1e-6)&(lo-b>1.5+1e-6))
        if not np.any(effect):
            continue
        fit = gemmi.superpose_positions(dst,src)
        if not fit.rmsd<.35-1e-6:
            continue
        r,t = np.array(fit.transform.mat.tolist()),np.array(fit.transform.vec.tolist())
        shift = np.linalg.norm(x@r.T+t-y,axis=1)
        for i in np.flatnonzero(effect & (shift>2+1e-6)):
            found[pos,keys[i]] = (comp,delta,float(shift[i]))
    return found


def verify_witnesses(reference, guard):
    indices = {int(k[0]) for k in reference}
    declared = {(k,atom) for k,v in guard["side_evidence"].items()
                for atom in v.get("first_torsion_witness",[])}
    require(reference.keys()==declared and sorted(indices)==guard["first_torsion_positions"],
            f"Independent chi1 disagreement: {sorted(reference.keys() ^ declared)}")
    if indices:
        require(guard["decision"]=="protect" and "target_facing_change" in guard["keep"],
                "Unprotected reference witness")
    for (pos,key),(_,angle,shift) in reference.items():
        ev=guard["side_evidence"][pos]
        declared_shift=next(x["displacement"] for x in ev["atoms"] if x["name"]==key)
        require(abs(angle-abs(ev["chi_change"][0]))<1e-5 and abs(shift-declared_shift)<1e-6,
                "Independent torsion or distal displacement mismatch")
    return len(indices)


def context_signature(row):
    """Nearby component observations only. No occupancy or binding inference."""
    obs = row["projection"]["by_frame"]
    signature=[]
    for frame in ("core","pocket"):
        f=obs[frame]
        if f["status"]!="observed" or not f["crystal_checked"]:
            return None
        signature.append({k:(v["neighbor"][4],v["neighbor"][-1] if k.endswith("metal") else "")
                          for k,v in f["observations"].items()
                          if k.endswith(("metal","other_component","other_polymer"))})
    return signature


def context_changes(a,b):
    if a is None or b is None:
        return {"context_unresolved"}
    out=set()
    for k in set().union(*a,*b):
        left,right=[s.get(k) for s in a],[s.get(k) for s in b]
        if left==right:
            continue
        if left[0]==left[1] and right[0]==right[1]:
            out.add("near_"+k.split("/")[1])
        else:
            out.add("context_frame_dependent")
    return out


def chain_sequences(db,state):
    """Index the exact deposited monomers of each assigned chain in Holo order."""
    result=[]
    for label,v in sorted(state["chains"].items()):
        row=db.execute("select seq from chain where id=?",(v["chain_id"],)).fetchone()
        require(row is not None,"Missing deposited chain")
        result.append((label,row[0]))
    return tuple(result)


def stratify(case, files, out, entries, i, register):
    path=out/f"site{i:02}.sqlite"
    checked(path,files["sha256"])
    require(files["key"]==case["sid"],"Mismatched site")
    counts=Counter()
    examples={}
    limits={}
    def rows(kind):
        for k,data in rd.execute("select key,payload from data where kind=? order by key",(kind,)):
            yield k,unpack(data)
    with closing(readonly(path)) as rd:
        source=dict(rows("source"))["H"]
        target=source["target"]
        ref={"H":None}
        if not target["has_alt"] and all(x[-1]>=.5 for x in target["atoms"]):
            ref["H"]=[target["xyz"],target["xyz"]]
        for key,placement in rows("placement"):
            ref[key]=placement.get("projected")
            counts["placement_"+placement["status"]]+=1
        states,seq,coverage={},{},{}
        with closing(readonly(register/"chains.sqlite")) as db:
            for k,s in rows("state"):
                states[k]=reference_state(s,ref[k])
                seq[k]=chain_sequences(db,s)
                coverage[k]=tuple(s["ca_index"])
        context={k:context_signature(a) for k,a in rows("HA")}
        info=dict(rows("relation"))
        counts.update({k:v for k,v in files["counts"].items() if k in
                       {"base","pairs","records","matched","direct_fallback","diagnostic_only","excluded"}})
        for kind in ("HA","AA","symmetric"):
            for key,g in rows("guard_"+kind):
                if kind=="AA":
                    b,a=key.split("|")
                elif kind=="HA":
                    a,b="H",key
                else:
                    a,b=key,str(info[key]["pid"])+"."+str(info[key]["base_no"])
                decision = g["decision"]
                counts[kind]+=1
                counts[kind+"_"+decision]+=1
                counts.update(kind+"_keep_"+x for x in g["keep"])
                counts.update(kind+"_unknown_"+x for x in g["uncertain"])
                if g["uncertain"]:
                    counts[kind+"_any_unknown"]+=1
                verified=witnesses(states[a],states[b])
                n=verify_witnesses(verified,g)
                if ref[a] is not None and ref[b] is not None:
                    counts[kind+"_dual"]+=1
                if states[a].keys() & states[b].keys():
                    counts[kind+"_chi1_assessable"]+=1
                if n:
                    counts[kind+"_chi1"]+=1
                    counts[kind+"_positions"]+=n
                    counts[kind+"_atoms"]+=len(verified)
                if kind!="AA":
                    continue
                level="within" if info[a]["pid"]==info[b]["pid"] else "across"
                counts[level]+=1
                counts[level+"_"+decision]+=1
                if n:
                    counts[level+"_chi1"]+=1
                if (g.get("mask_sensitivity") or {}).get("ca_threshold_changes"):
                    counts["mask_flip"]+=1
                for threshold,small in g["ca_only"].items():
                    prefix="ca"+threshold
                    if small is None:
                        counts[prefix+"_unmeasured"]+=1
                    elif small:
                        counts[prefix]+=1
                        counts[prefix+"_"+decision]+=1
                        if n:
                            counts[prefix+"_chi1"]+=1
                        if states[a].keys() & states[b].keys():
                            counts[prefix+"_chi1_assessable"]+=1
                        if "receptor_footprint_change" in g["keep"]:
                            counts[prefix+"_footprint"]+=1
                        if "chain_motion" in g["keep"]:
                            counts[prefix+"_chain"]+=1
                    elif n:
                        counts[prefix+"_high_chi1"]+=1
                if n and g["ca_only"]["1.0"] and "small_chi1" not in examples:
                    atom=max(verified,key=lambda q:verified[q][2])
                    examples["small_chi1"]=[key,atom,verified[atom]]
                if decision=="no_trigger":
                    reasons=context_changes(context[a],context[b])
                    if reasons:
                        counts["context_caution"]+=1
                    if seq[a]!=seq[b]:
                        reasons.add("different_deposited_sequences")
                    if coverage[a]!=coverage[b]:
                        reasons.add("different_ca_masks")
                    if info[a]["flags"]&256 or info[b]["flags"]&256:
                        reasons.add("construct_flag_to_holo")
                    if reasons:
                        counts["no_trigger_caution"]+=1
                        counts.update("caution_"+reason for reason in reasons)
                        limits[key]=sorted(reasons)
                        for reason in sorted(reasons):
                            examples.setdefault(reason,key)
    expected=entries
    require((counts["HA"],counts["AA"],counts["symmetric"])==expected,"Wrong assessment count")
    require(counts["within"]==case["within"] and counts["across"]+counts["within"]==case["edges"],
            "Comparison strata")
    return dict(sid=case["sid"],component=case["g"],layer=case["layer"],chains=case["chains"],
                stratum=case["i"],heavy=case["n"]>=100,counts=dict(counts),
                seconds=files["seconds"],bytes=path.stat().st_blocks*512,
                examples=examples,keep_separate=limits)


def one_site(job):
    return stratify(*job)


def main(args):
    path=args.out
    config=json.loads((path/"run.json").read_bytes())
    report=json.loads((path/"completed.json").read_bytes())
    audit=json.loads(args.audit.read_bytes())
    pin=hashlib.sha256(json.dumps(config,sort_keys=True,separators=(",",":")).encode()).hexdigest()
    require(report["config"]==audit["config"]==pin,"Measurement and audit identity")
    require(not args.report.exists(),"New report required")
    cases=selection(args,config)
    checked(args.register/"chains.sqlite",config["input_pins"]["register/chains.sqlite"])
    require(len(cases)==len(report["files"])==len(audit["sites"]),"Site count")
    jobs=[]
    for i,(case,item) in enumerate(zip(cases,report["files"]),1):
        eligible=sum(not x[-2]&255 for x in case["eligible"])
        expected=eligible,case["edges"],eligible-case["n"]
        jobs.append((case,item,path,expected,i,args.register))
    jobs.sort(key=lambda x:-x[0]["edges"])
    with ProcessPoolExecutor(args.jobs,mp_context=multiprocessing.get_context("spawn")) as pool:
        results=list(pool.map(one_site,jobs))
    total=Counter()
    for item in results:
        total.update(item["counts"])
    for name,tag in [("HA","HA"),("AA","AA"),("symmetric","symmetric_check")]:
        require(total[name]==audit["counts"].get(tag,0),"Audited set mismatch")
    dump(args.report,dict(config=pin,completion=digest(path/"completed.json")[0],
                          review=digest(args.audit)[0],totals=dict(total),sites=results))
    print(total)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("out","development","report","audit","register"):
        p.add_argument("--"+name,type=Path,required=True)
    p.add_argument("--manifest-pin",required=True)
    p.add_argument("--freeze-pin")
    p.add_argument("--jobs",type=int,choices=range(1,33),default=1)
    p.add_argument("--subset",choices=("first8","remaining132","holdout60"),required=True)
    main(p.parse_args())
