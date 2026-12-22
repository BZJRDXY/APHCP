"""Pilot measurements on signed development inputs. Outputs are research evidence only."""
import argparse
from collections import Counter
from contextlib import ExitStack, closing
from functools import lru_cache
from itertools import combinations, groupby, islice
import json
import os
from pathlib import Path
import platform
import sqlite3
import time
import zlib

import gemmi
import numpy as np
import scipy

from triplet_chain_lookup import get_relation, open_register
from triplet_manifest import check_seal
from triplet_project import fingerprint, project_site
from triplet_redundancy import geometry_plan
from triplet_sources import checked, digest, dump, readonly, require
from triplet_motion_atoms import Model, Neighborhood
from triplet_motion_math import Frame, pair_changes
from triplet_motion_state import Layout, State, check_image
from triplet_motion_compare import add_fixed, compare, equivalent, packed, project
from triplet_motion_space import local_support, Window
from triplet_motion_guard import assess, measured_target, placement


def frozen_panel(dev, manifest_pin, pilot_pin):
    checked(dev/"manifest.json",manifest_pin)
    meta = json.loads((dev/"manifest.json").read_bytes())
    require(meta["scope"]=="development" and meta["state"]=="PANEL_ONLY","Expected development inputs")
    for f in ("first8.ids","first8.json","schema.json","panel.jsonl"):
        checked(dev/f,meta["files"][f])
    require(meta["files"]["first8.ids"]==pilot_pin,"Wrong pilot")
    ids = (dev/"first8.ids").read_text().splitlines()
    require(len(ids)==len(set(ids))==8,"Wrong input count")
    with (dev/"panel.jsonl").open() as f:
        cases = [json.loads(line) for line in islice(f,8)]
    require([v["sid"] for v in cases]==ids,"Wrong input order")
    schema = json.loads((dev/"schema.json").read_bytes())
    paths = [(Path(k),v) for k,v in schema["upstream"].items()]
    pins = {("register/" if "chain-map" in str(f) else "geometry/" if "redundancy" in str(f)
             else "candidate/")+f.name:v for f,v in paths}
    require(len(pins)==len(paths)==8,"Input inventory")
    return cases,pins,json.loads((dev/"first8.json").read_bytes())


def code_pin():
    here = Path(__file__).resolve().parent
    dependencies = ("triplet_chain_lookup","triplet_manifest","triplet_project",
                    "triplet_sources","triplet_redundancy","triplet_symmetry")
    files = set(here.glob("triplet_motion*.py")) | {here/(k+".py") for k in dependencies}
    return {p.name:digest(p)[0] for p in sorted(files)}


def upstream(args, stack, pins):
    c,ch,m = open_register(args.source,args.geometry,args.register,pins["register/verified.json"])
    for db in (c,ch,m):
        stack.callback(db.close)
    sha = pins["candidate/candidates.sqlite"]
    dest = args.source.parent
    acceptance = dest/"acceptance.json"
    result = check_seal(args.source,acceptance,pins["candidate/acceptance.json"],args.closeout)
    require(result["sha256"]==sha,"Wrong upstream candidate release")
    checked(args.register/"numbering.sqlite",pins["register/numbering.sqlite"])
    v = json.loads((args.register/"verified.json").read_bytes())
    require((v["geometry_seal"],v["mapping_sha"],v["chains_sha"])==
            (pins["geometry/verified.json"],pins["register/mapping.sqlite"],pins["register/chains.sqlite"]),
            "Snapshot mismatch")
    g = json.loads((args.geometry/"verified.json").read_bytes())
    require(g["references"]["groups"][0]==pins["geometry/groups.sqlite"],"Wrong groups")
    c.row_factory = sqlite3.Row
    src = json.loads(c.execute("select value from metadata where key='source'").fetchone()[0])
    dbs = [stack.enter_context(closing(readonly(d))) for d in (
           args.geometry/"groups.sqlite",src["site_index"]["path"],src["pair_index"]["path"])]
    return (c,ch,m),*dbs


def panel_inputs(db, case):
    reg,geo,site,pairs = db
    sid = case["sid"]
    first,npair,ncopy,binding,restriction = site.execute(
        "select first_json,pairs,copies,binding,restriction from structural where sid=?",(sid,)).fetchone()
    (_,holo,src),excluded,_ = project_site(pairs,sid,json.loads(first))
    identity = holo["holo_identity"]
    require(fingerprint(identity)==case["spec_sha"] and restriction==case["restriction"],"Changed scope")
    items = {(pdb,q):(sha,r) for pdb,sha,_,_,_,records in src for q,r in enumerate(records)}
    rows = reg[0].execute("select * from candidates where sid=? order by pid,qualified_no",(sid,)).fetchall()
    require(ncopy==len(rows)==len(case["eligible"]) and npair==case["total_pairs"],"Delivery counts")
    prepared,base = [],[]
    for row,fields in zip(rows,case["eligible"]):
        pid,q = row["pid"],row["qualified_no"]
        sha,r = items.pop((row["apo_pdb"],q))
        require((binding,restriction,sha)==(row["binding"],row["restriction"],row["receipt_sha"])
                and r[:4]==[row["record_no"],json.loads(row["observation"]),row["apo_assembly_path"],
                             json.loads(row["mapped_site"])] and fingerprint(holo["holo_target_members"])
                ==row["target_evidence_sha"] and identity==json.loads(row["holo_identity"]),"Wrong qualification")
        relation = get_relation(*reg,pid,q)
        plan = geometry_plan(reg[0],geo,pid,q)
        a = [row[k] for k in ("pid","qualified_no","record_no","apo_pdb","apo_revision","apo_sha",
                              "apo_assembly","apo_model","cid","aid","mid","receipt_sha")]
        require(a+[relation["flags"],plan["base_no"]]==fields,"Nonmatching panel tuple")
        if not relation["flags"]&255 and plan["base_no"]==q:
            base.append([pid,q])
        prepared.append((row,relation,plan))
    require(not items and base==case["base"] and fingerprint(list(combinations(base,2)))==case["edge_sha"],
            "Base or edge key mismatch")
    return prepared,holo["holo_target_members"],excluded


def encode(value):
    def scalar(x):
        if isinstance(x,np.generic):
            return x.item()
        if isinstance(x,np.ndarray):
            return x.tolist()
        raise TypeError(type(x))
    return zlib.compress(json.dumps(value,default=scalar,sort_keys=True,separators=(",",":"),
                                    allow_nan=False).encode(),2)


def store(db,kind,k,entry):
    db.execute("insert into data values(?,?,?)",(kind,k,encode(entry)))


def restoration(layout, holo, state, base, plan, direct, environment, ligand, domains):
    origin, fits = base
    cert = plan["transform"]
    t = Frame(np.asarray(cert["rotation"]),np.asarray(cert["translation"]))
    try:
        checks = check_image(layout,origin,state,cert,t)
        result, cand = compare(layout,holo,state,None,reuse=(fits,t),domains=domains)
        result["projection"] = project(environment,ligand,cand)
        delta = {name:float(abs(direct["fits"][name]["anchor_rmsd"]-d["anchor_rmsd"]))
                 for name,d in result["fits"].items() if "anchor_rmsd" in d}
        unequal = [k for k in result if not equivalent(result[k],direct[k])]
        return dict(status="direct_fallback" if unequal else "matched",base=origin.key,checks=checks,
                    different=unequal,anchor_delta_A=delta)
    except ValueError as exc:
        return dict(status="direct_fallback",base=origin.key,error=str(exc))


def domain_masks(layout, spec):
    """Source-defined regions in deposited Holo numbering. Do not infer a hinge by fitting."""
    if spec is None:
        return None
    require(spec.get("evidence") and len(spec["regions"])>=2,"Missing region evidence")
    masks = {}
    used = np.zeros(len(layout.keys),bool)
    for name,segments in spec["regions"].items():
        mask = np.zeros_like(used)
        for inst,first,last in segments:
            start,stop = layout.regions[inst]
            require(1 <= first <= last <= stop-start,"Domain interval out of range")
            mask[start+first-1:start+last] = True
        require(mask.any() and not (used & mask).any(),"Overlapping or empty domain")
        used |= mask
        masks[name] = mask
    return masks


def consensus_site(layout, left, right):
    """Internal distances on unambiguous local positions only. No global fit or upgrade."""
    mask = left.valid & right.valid & layout.mask
    return dict(source=left.key,target=right.key,indices=np.flatnonzero(mask).tolist(),
                expected=len(layout.pocket),scope="consensus_pocket_only",
                distances=pair_changes(left.ca[mask],right.ca[mask],layout.chains[mask]))


def edge_payload(context, pair):
    layout, states, fixed, refs, domains, projections, holo = context
    x,y = pair
    a,b = states[x],states[y]
    # Source b -> target a, in numerical (pid,q) order, not lexical order.
    record,_ = compare(layout,b,a,fixed,reference=refs[x],domains=domains)
    risk = assess(layout,b,a,record,projections[y],projections[x],holo)
    return x+"|"+y, encode(record), encode(risk), risk["decision"]


def original_payload(context, prepared):
    """All mapped copies of one pair. Only return compact states, never a full structure."""
    layout,holo,target,grid,domains = context
    @lru_cache(maxsize=2)
    def original(path,pin,pdb,num):
        return Model(path,pin,pdb,num)
    started = time.monotonic()
    prior, rows = {}, []
    def emit(kind, key, data):
        rows.append((kind,key,data))
    for r,link,g in prepared:
        key = f'{r["pid"]}.{r["qualified_no"]}'
        meta = {k:r[k] for k in ("pid","qualified_no","record_no","apo_pdb","apo_revision","apo_sha",
                                 "apo_assembly","apo_model","cid","aid","mid","receipt_sha","annotation",
                                 "restriction","role","structural_use","resolution","r_free")}
        meta.update(flags=link["flags"],base_no=g["base_no"],findings=link["findings"],
                    methods=[p["method"] for p in link["pairs"]])
        emit("relation",key,meta)
        if link["flags"] & 255:
            # Permit only ambiguous alignment away from an otherwise verified pocket.
            if link["flags"] & 255 == 1:
                obj = original(r["apo_path"],r["apo_sha"],r["apo_pdb"],r["apo_model"])
                limited = State(layout,obj,link)
                emit("local_control",key,consensus_site(layout,holo,limited))
            continue
        obj = original(r["apo_path"],r["apo_sha"],r["apo_pdb"],r["apo_model"])
        state = State(layout,obj,link)
        emit("state",key,state)
        probe = Neighborhood(obj,r["apo_assembly"],state.instances.values())
        measurement, fits = compare(layout,holo,state,None,domains=domains)
        measurement["projection"] = project(probe,target,fits)
        measurement["support"] = local_support(layout,holo,state,target["xyz"],fits["core"][0])
        measurement["space"] = grid.measure(probe,fits["core"][0])
        measurement["original_issues"] = dict(obj.issues)
        measurement["assignment"] = state.instances
        emit("placement",key,placement(layout,holo,state,target,obj,r["apo_assembly"]))
        if g["transform"] is None:
            prior[key]=(state,fits)
        else:
            source = prior[f'{r["pid"]}.{g["base_no"]}']
            check = restoration(layout,holo,state,source,g,measurement,probe,target,domains)
            measurement["reuse_source"] = source[0].key
            emit("reuse",key,check)
        emit("result",key,(measurement, fits["core"][0] if g["transform"] is None else None))
    return rows,original.cache_info().misses,time.monotonic()-started


def pair_groups(prepared):
    # Each symmetry base and every dependent copy must travel together.
    for _,group in groupby(prepared,key=lambda t:t[0]["pid"]):
        yield [(dict(row),link,plan) for row,link,plan in group]


def run_site(db, case, out, domains_spec=None, edge_map=None, model_map=None):
    start = time.monotonic()
    prepared,members,excluded = panel_inputs(db,case)
    row,reg,_ = next(t for t in prepared if not t[1]["flags"]&255)
    layout = Layout(reg)
    domains = domain_masks(layout,domains_spec)
    ident = json.loads(row["holo_identity"])
    model = Model(row["holo_path"],row["holo_sha"],row["holo_pdb"],ident["model_scope"][0])
    holo = State(layout,model,reg,holo=True)
    target = model.target(ident,members)
    projections = {"H": measured_target(holo,target)}
    drop = {(target["members"][a[0]]["identity"][0],a[4]) for a in target["atoms"]}
    reference = Neighborhood(model,ident["assembly"],holo.instances.values(),drop)
    environment = reference.probe(target["xyz"],target["atoms"])
    grid = Window(target["xyz"],reference)
    # Never reuse an interrupted database or its journal.
    temp = out.with_suffix(f".{time.time_ns()}.partial")
    stats = Counter(excluded=excluded, pairs=case["total_pairs"], records=len(prepared))
    states,base,prior,pending = {},[],{},{}
    with closing(sqlite3.connect(temp)) as dst:
        # Large variable-sized blobs use overflow pages much earlier in a WITHOUT ROWID table.
        if case["edges"]>=500:
            dst.execute("pragma page_size=16384")
        dst.execute("create table data(kind text, key text, payload blob not null,primary key(kind,key))")
        store(dst,"state","H",holo.record())
        model_start = time.monotonic()
        context = (layout,holo,target,grid,domains)
        groups = pair_groups(prepared)
        copies = (model_map(context,groups) if model_map else
                  (original_payload(context,group) for group in groups))
        elapsed_inputs = 0.
        stats["model_parses"] = 1
        for rows,parses,seconds in copies:
            elapsed_inputs += seconds
            stats["model_parses"] += parses
            for kind,key,data in rows:
                if kind=="result":
                    rec,frame = data
                    pending[key] = rec
                    if "reuse_source" not in rec:
                        base.append(states[key])
                        prior[key] = frame
                    continue
                if kind=="relation" and data["flags"] & 255:
                    stats["diagnostic_only"] += 1
                if kind=="state":
                    states[key] = data
                    data = data.record()
                elif kind=="placement":
                    projections[key] = data
                elif kind=="local_control":
                    stats["local_controls"] += 1
                elif kind=="reuse":
                    stats[data["status"]] += 1
                store(dst,kind,key,data)
        require(len(base)==case["n"],"Wrong base count")
        fixed = np.logical_and.reduce([holo.valid]+[t.valid for t in states.values()])
        store(dst,"source","H",dict(identity=ident,layout=layout.record(),target=target,
                                    reference_environment=environment, fixed_mask=packed(fixed),
                                    domains=domains_spec,original_issues=dict(model.issues),sid=layout.sid))
        t1 = model_start
        for key,measurement in pending.items():
            add_fixed(layout,holo,states[key],fixed,measurement)
            risk = assess(layout,holo,states[key],measurement,projections["H"],projections[key])
            store(dst,"guard_HA",key,risk)
            stats["HA_"+risk["decision"]] += 1
            stats["holo_apo"] += 1
            stats.update(measurement["flags"])
            store(dst,"HA",key,measurement)
        t2 = time.monotonic()
        refs = prior
        context = (layout,{a.key:a for a in base},fixed,refs,domains,
                   {a.key:projections[a.key] for a in base},holo)
        pairs = combinations((a.key for a in base),2)
        edges = (edge_map(context,pairs) if edge_map else
                 (edge_payload(context,pair) for pair in pairs))
        for key,raw,risk,decision in edges:
            dst.executemany("insert into data values(?,?,?)", (("AA",key,raw),("guard_AA",key,risk)))
            stats["AA_"+decision] += 1
            stats["apo_apo"] += 1
            a,b = key.split("|")
            if a.split(".")[0]==b.split(".")[0]:
                stats["within"] += 1
        # Include a direct check against its own source for each non-base copy.
        # These extra comparisons are outside the pre-registered unordered edge count.
        for key,state in states.items():
            if key in prior:
                continue
            rec = pending[key]
            origin = rec["reuse_source"]
            pair,_ = compare(layout,state,states[origin],fixed,domains=domains)
            store(dst,"symmetric_check",key,pair)
            risk = assess(layout,state,states[origin],pair,projections[key],projections[origin],holo)
            store(dst,"guard_symmetric",key,risk)
            stats["sym_"+risk["decision"]] += 1
            stats["symmetric_checks"] += 1
        require(stats["apo_apo"]==case["edges"] and stats["within"]==case["within"], "Edge count")
        stats["base"] = len(base)
        stats["fixed_ca"] = int(fixed.sum())
        stats["fixed_pocket"] = int((fixed & layout.mask).sum())
        stats["pocket"] = len(layout.pocket)
        dst.commit()
        require(dst.execute("pragma integrity_check").fetchall()==[("ok",)],"Result integrity")
    os.link(temp,out)
    temp.unlink()
    t3 = time.monotonic()
    return dict(pdb=case["pdb"], counts=dict(stats),key=case["sid"],sha256=digest(out)[0],
                seconds=dict(input=t1-start,holo_apo=t2-t1,apo_apo=t3-t2,total=t3-start,
                             pair_work_sum=elapsed_inputs))


def run(args):
    begin = time.time()
    cases,pins,expected = frozen_panel(args.development,args.manifest_pin,args.pilot_pin)
    require(bool(args.domains)==bool(args.domain_pin),"Require domain file and matching pin")
    domains = {}
    if args.domains:
        checked(args.domains,args.domain_pin)
        domains = json.loads(args.domains.read_bytes())
        require(domains.keys() <= {case["sid"] for case in cases},"Unknown domain site")
    config = dict(input_pins=pins,manifest=args.manifest_pin,pilot=args.pilot_pin,code=code_pin(),
                  domain_pin=args.domain_pin,
                  python=platform.python_version(),gemmi=gemmi.__version__,numpy=np.__version__,
                  scipy=scipy.__version__,purpose="DEVELOPMENT_FIRST_EIGHT",units=["angstrom","degree"])
    out = args.out
    out.mkdir(parents=True,exist_ok=True)
    with ExitStack() as stack:
        db = upstream(args,stack,pins)
        lock = (out/"run.lock").open("a")
        import fcntl
        stack.enter_context(lock)
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        prefix = out/"run.json"
        if prefix.exists():
            require(config==json.loads(prefix.read_bytes()),"Use a different destination for different inputs/code")
        else:
            dump(prefix,config)
        done = []
        for i,case in enumerate(cases,1):
            f = out/f"site{i:02}.sqlite"
            receipt = f.with_suffix(".json")
            if receipt.exists():
                data = json.loads(receipt.read_bytes())
                require(data["key"]==case["sid"] and data["config"]==fingerprint(config),"Stale receipt")
                checked(f,data["sha256"])
            else:
                for orphan in (f,f.with_suffix(".partial")):
                    if orphan.exists():
                        orphan.rename(out/(orphan.name+f".incomplete.{time.time_ns()}"))
                data = run_site(db,case,f,domains.get(case["sid"]))
                data["config"] = fingerprint(config)
                dump(receipt,data)
            done.append(data)
            print(i,data["pdb"],data["counts"],data["seconds"],flush=True)
            if i==args.stop_after and i<len(cases):
                return
        totals = sum((Counter(item["counts"]) for item in done),Counter())
        for key,field in [("records","qualified"),("base","basic"),("holo_apo","pass_register"),
                          ("apo_apo","edges"),("within","within"),("pairs","total_pairs")]:
            require(totals[key]==expected[field],f"Mismatch: {key}")
        require(code_pin()==config["code"],"Code changed during execution")
        frozen_panel(args.development,args.manifest_pin,args.pilot_pin)
        # Seal only if eligibility and original site/pair snapshots are still current.
        check_seal(args.source,args.source.parent/"acceptance.json",pins["candidate/acceptance.json"],
                   args.closeout)
        seal = out/"completed.json"
        if not seal.exists():
            dump(seal,dict(config=fingerprint(config),scope=config["purpose"],totals=dict(totals),
                           files=done,last_invocation_start=begin,finished=time.time()))
        else:
            require(json.loads(seal.read_bytes())["files"]==done,"Changed completion inventory")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("source","register","geometry","closeout","development","out"):
        parser.add_argument("--"+name,type=Path,required=True)
    parser.add_argument("--manifest-pin",required=True)
    parser.add_argument("--pilot-pin",required=True)
    parser.add_argument("--domains",type=Path)
    parser.add_argument("--domain-pin")
    parser.add_argument("--stop-after",type=int,choices=range(1,9),default=8)
    run(parser.parse_args())
