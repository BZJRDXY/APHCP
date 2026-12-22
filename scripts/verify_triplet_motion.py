"""Independent readback. No measurement masks, transform, fit or scorer imports."""
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from contextlib import closing
from functools import lru_cache
from itertools import combinations
import argparse
import hashlib
import json
import multiprocessing
from pathlib import Path
import re
import zlib

import gemmi
import numpy as np
from scipy.spatial.transform import Rotation
from scipy.spatial.distance import pdist, cdist
from triplet_sources import checked, dump, readonly, require


def unpack(v):
    return json.loads(zlib.decompress(v))


def unmask(s,n):
    bits = np.unpackbits(np.frombuffer(bytes.fromhex(s),dtype=np.uint8),bitorder="little")
    require(n<=len(bits)<n+8 and not bits[n:].any(),"Bad mask length")
    return bits[:n].astype(bool)


def independent_rotation(a,b):
    """Quaternion solution to absolute orientation, maximizing a quadratic form."""
    cov = a.T @ b
    tr = np.trace(cov)
    vec = np.array([cov[1,2]-cov[2,1],cov[2,0]-cov[0,2],cov[0,1]-cov[1,0]])
    k = np.empty((4,4))
    k[:3,:3] = cov + cov.T - tr*np.eye(3)
    k[3,:3] = k[:3,3] = vec
    k[3,3] = tr
    w = np.linalg.eigh(k)[1][:,-1]
    return Rotation.from_quat(w).as_matrix()


def operators(block,assembly):
    ops = block.get_mmcif_category("_pdbx_struct_oper_list.")
    raw = {}
    for k,name in enumerate(ops["id"]):
        r = [[float(ops[f"matrix[{i}][{j}]"][k]) for j in range(1,4)] for i in range(1,4)]
        t = [float(ops[f"vector[{i}]"][k]) for i in range(1,4)]
        raw[name] = np.array(r),np.array(t)
    gen = block.get_mmcif_category("_pdbx_struct_assembly_gen.")
    count, results = Counter(), {}
    for asm,expr,labels in zip(gen["assembly_id"],gen["oper_expression"],gen["asym_id_list"]):
        if asm != assembly:
            continue
        require(expr.count("(")<=1, "Composed operators outside independent pilot reader")
        for tok in expr.strip("()").split(","):
            tok = tok.strip()
            if re.fullmatch(r"\d+-\d+",tok):
                a,b = map(int,tok.split("-"))
                names = map(str,range(a,b+1))
            else:
                names = [tok]
            for op in names:
                for sub in labels.split(","):
                    label = sub.strip()
                    count[label] += 1
                    results[f"{count[label]}.{label}"] = (op,*raw[op])
    return results


@lru_cache(1)
def atom_source(filename,pin,model):
    checked(filename,pin)
    block = gemmi.cif.read(filename).sole_block()
    cols = "id label_asym_id label_seq_id label_comp_id label_atom_id label_alt_id occupancy Cartn_x Cartn_y Cartn_z pdbx_PDB_model_num type_symbol"
    cols += " label_entity_id auth_seq_id pdbx_PDB_ins_code"
    protein=set(block.find_values("_entity_poly.entity_id"))
    ca,atoms,tags,auth = defaultdict(list),{},defaultdict(set),{}
    positions,qualities = defaultdict(list),{}
    for record in block.find(["_atom_site."+k for k in cols.split()]):
        serial,lab,num,res,name,tag,occ,x,y,z,m,el,entity,author,ins = record
        if int(m)!=model or occ in ("?",".") or float(occ)<=0 or el in ("H","D","T"):
            continue
        xyz = np.array((float(x),float(y),float(z)))
        seq = int(num) if num.isdigit() else None
        name = gemmi.cif.as_string(name)
        require(int(serial) not in atoms,"Repeated atom number")
        atoms[int(serial)] = (lab,seq,res,name,tag,xyz)
        qualities[int(serial)] = (el.upper(),float(occ))
        if entity in protein and float(occ)>=.5:
            auth[int(serial)] = gemmi.cif.as_string(author)+gemmi.cif.as_string(ins)
        if seq:
            positions[lab,seq].append(int(serial))
            if tag not in ("?","."):
                tags[lab,seq].add(tag)
            if name=="CA":
                ca[lab,seq].append((res,tag,xyz))
    return block,ca,atoms,tags,auth,positions,qualities


def read_source(filename,pin,assembly,model):
    block,ca,atoms,tags,*_ = atom_source(filename,pin,model)
    return operators(block,assembly),ca,atoms,tags


def check_positions(layout, state, source, root, register, sequence, stats, error, eid, inventory):
    is_h = state["key"]=="H"
    n = len(layout["names"])
    xyz = np.full((n,3),np.nan)
    ops,ca,raw,tags = source
    positions,qualities = inventory
    for inst,chain in state["chains"].items():
        start,stop = layout["regions"][inst]
        opname,rot,shift = ops[chain["instance"]]
        require(opname==chain["operator"],"Operator disagrees with assembly table")
        label = chain["label"]
        required = sequence.execute("""select c.id,i.label,i.operator from instance i join chain c
          using(eid,model,label) where i.eid=? and i.assembly=? and i.model=? and i.instance=?""",
          (eid,chain["assembly"],chain["model"],chain["instance"])).fetchone()
        require(required==(chain["chain_id"],label,opname),"Instance not in source register")
        if is_h:
            match = {i:i for i in range(1,stop-start+1)}
        else:
            spans = register.execute("""select segments from bridge b join register r on b.reg=r.id
                    where b.h=? and b.a=?""",(root["chains"][inst]["chain_id"],chain["chain_id"])).fetchone()
            require(spans,"Missing bridge")
            match = {i+k:j+k for i,j,m in json.loads(spans[0]) for k in range(m)}
        chain_row = sequence.execute("""select label,author,entity,monomers from chain c join sequence s
                       on s.id=c.seq where c.id=?""",(chain["chain_id"],)).fetchone()
        require(chain_row[:3]==(label,chain["author"],chain["entity"]),"Chain identity")
        monomers = json.loads(chain_row[3])
        for i,j in match.items():
            idx = start+i-1
            expected = layout["names"][idx]
            found = ca.get((label,j),[])
            if not found or expected in ("UNK","?","X") or monomers[j-1]!=expected:
                continue
            alts = [tag for res,tag,p in found]
            if (any(res!=expected for res,tag,p in found) or "?" in alts or
                    len(alts)!=len(set(alts)) or
                    ("." in alts and len(alts)>1) or
                    ("." not in alts and set(alts)!=tags[label,j]) or
                    any(not np.array_equal(p,found[0][2]) for res,tag,p in found)):
                continue
            xyz[idx] = rot @ found[0][2]+shift
        for k,rec in state["pocket"].items():
            idx=int(k)
            if not start<=idx<stop:
                continue
            j = match[idx-start+1]
            require(j==rec["label_seq"],"Wrong local position")
            require(sorted(a[0] for a in rec["atoms"])==sorted(positions.get((label,j),[])),
                    "Incomplete atom inventory")
            for serial,name,el,alt,occ,point in rec["atoms"]:
                lab,pos,comp,a,tag,p = raw[serial]
                require((lab,pos,comp,a,tag)==(label,j,rec["comp"],name,alt or "."),"Atom identity")
                element,q=qualities[serial]
                require(el==element and abs(q-occ)<1e-6 and (q>=.5)==(occ>=.5), "Atom quality")
                error("atom_A",rot@p+shift,point)
                stats["pocket_atoms"]+=1
    idx = np.flatnonzero(np.isfinite(xyz).all(axis=1))
    require(idx.tolist()==state["ca_index"],"Independent CA mask")
    error("atom_A",xyz[idx],state["ca"])
    stats["ca_positions"]+=len(idx)
    return xyz


def contact_check(source, state, result, raw, error, stats):
    """Direct distance matrix versus indexed neighborhoods, receptor channels only."""
    if "rotation" not in result["fits"]["core"]:
        return
    ops,_,atoms,_ = raw
    f = result["fits"]["core"]
    target = source["target"]
    pts = np.asarray(target["xyz"])@np.asarray(f["rotation"]).T+f["translation"]
    obs = result["projection"]["by_frame"]["core"]["observations"]
    by_member = np.array([item[0] for item in target["atoms"]])
    for channel in ("backbone","sidechain"):
        xyz = []
        for chain in state["chains"].values():
            _,r,t = ops[chain["instance"]]
            q = [p for lab,num,res,name,tag,p in atoms.values()
                 if lab==chain["label"] and (name in {"N","CA","C","O","OXT"})==(channel=="backbone")]
            if q:
                xyz.append(np.array(q)@r.T+t)
        minimum = np.full(len(pts),np.inf)
        if xyz:
            full = np.concatenate(xyz)
            for off in range(0,len(full),4096):
                minimum = np.minimum(minimum,cdist(pts,full[off:off+4096]).min(axis=1))
        for m in range(len(target["members"])):
            local = by_member==m
            found = obs.get(f"{m}/{channel}")
            d = float(minimum[local].min())
            require(bool(found)==(d<=5.0),"Receptor neighbor presence")
            if found:
                error("contact_A",d,found["min_A"])
                require(found["contact_indices"]==np.flatnonzero(local & (minimum<=2.5)).tolist(),
                        "Receptor contact atom set")
            stats["member_channels"]+=1


def receptor_metadata(filename, model):
    """Compatibility for historical external controls."""
    from triplet_sources import digest
    return atom_source(filename,digest(filename)[0],model)[4]


def raw_receptor(source, state, meta):
    ops,_,raw,_=source
    pos,ids=[],[]
    for chain in state["chains"].values():
        inst=chain["instance"]
        _,rot,t=ops[inst]
        for serial,(lab,num,comp,name,alt,point) in raw.items():
            if lab==chain["label"] and serial in meta and alt==".":
                ids.append([inst,num,meta[serial],comp,name,serial])
                pos.append(rot@point+t)
    return np.asarray(pos),ids


def verify_contacts(payload, projections, receptor, error):
    """Reconstruct the full intersection. Reject missing, invented and duplicated witnesses."""
    positions,ids=receptor
    require(len(positions)==len(ids) and len(projections)==2,"Missing raw positions")
    n=len(projections[0])
    want={}
    for offset in range(0,len(positions),2048):
        block=positions[offset:offset+2048]
        d,e=[cdist(p,block) for p in projections]
        for i,j in zip(*np.where(np.maximum(d,e)<1.8)):
            atom=ids[offset+j]
            want[i,atom[0],atom[-1]]=(atom,[d[i,j],e[i,j]])
    n_target=len({k[0] for k in want})
    n_receptor=len({k[1:] for k in want})
    for rec in payload["contacts"]:
        i,atom=rec["target"],rec["receptor"]
        require(type(i) is int and 0<=i<n and len(atom)==6, "Invalid contact index")
        match=want.pop((i,atom[0],atom[-1]),None)
        require(match and atom==match[0],"Unmatched contact atom")
        channel="backbone" if atom[4] in ("N","CA","C","O","OXT") else "sidechain"
        require(rec["kind"]==channel,"Contact class")
        error("contact_pair_A",np.asarray(match[1]),rec["distances"])
    require(not want,"Missing contacts")
    if not ids:
        require(payload["status"]=="no_receptor_observations","Missing receptor")
        return
    require((n_target,n_receptor)==(payload["target_atoms"],payload["receptor_atoms"]),"Contact counts")
    expected="repeated_overlap" if min(n_target,n_receptor)>=2 else "below_witness"
    require(payload["status"]==expected,"Incorrect contact result")


def check_local_control(control,source,case,link,c,raw_holo,error,stats):
    """Compare the deposited site pairs with no full register, filter or fitted transform."""
    a,b = link[:2]
    path,assignment,site = c.execute("""select apo_path,correspondence,mapped_site
        from candidates where pid=? and qualified_no=?""",(a,b)).fetchone()
    raw_apo = read_source(path,link[5],link[6],link[7])
    def coord(raw,inst,j):
        _,r,t = raw[0][inst]
        group = raw[1][inst.partition(".")[2],j]
        require(len(group)==1 and group[0][1]==".","Manual local reference required")
        return r @ group[0][2]+t
    ref = {}
    layout = source["layout"]
    for h,i,_,_,k,j,_,_ in json.loads(site):
        if h is None and k is None:
            [(h,k)] = json.loads(assignment)
        ref[layout["regions"][h][0]+i-1] = (coord(raw_holo,h,i),coord(raw_apo,k,j))
    require(control["scope"]=="consensus_pocket_only" and control["indices"]==sorted(ref) and
            len(ref)==case["mn"],"Limited control mismatch")
    x,y = zip(*(ref[k] for k in sorted(ref)))
    error("limited_distances_A",pdist(y)-pdist(x),control["distances"]["delta"])
    stats["local_controls"]+=1


def verify_decision(guard,row):
    """Check semantics and denominator, independently of whether a candidate is useful."""
    require(guard["scope"]=="diagnostic_only","Guard scope")
    decision = "protect" if guard["keep"] else "unresolved" if guard["uncertain"] else "no_trigger"
    require(decision==guard["decision"] and set(row["flags"])<=set(guard["uncertain"]),
            "Lost restrictions")
    strict={int(i) for i,ev in guard["side_evidence"].items() if ev.get("first_torsion_witness")}
    require(sorted(strict)==guard["first_torsion_positions"],"Missing first-torsion position")
    for ev in guard["side_evidence"].values():
        if ev.get("boundary"):
            require("numeric_boundary" in guard["uncertain"],"Missing threshold warning")
        if ev.get("member_effects"):
            require("member_distance_only" in guard["uncertain"],"Missing target member warning")
        if ev["status"]=="projection_distance_only":
            require(ev["status"] in guard["uncertain"] and not ev["large_chi"] and
                    not ev["first_torsion_witness"] and not ev["distal_target_effect"] and
                    any(a["target_effect"] and a["displacement"]<2. for a in ev["distal"]),
                    "Incorrect projection-only evidence")
        for diagnostic in ("short_target_effect","distal_target_effect"):
            if ev.get(diagnostic):
                require(diagnostic in guard["uncertain"],"Unreported partial evidence")
    for k in guard["first_torsion_positions"]:
        evidence = guard["side_evidence"][str(k)]
        require(evidence["status"]=="target_facing_change" and 1 in evidence["large_chi"] and
                evidence["first_torsion_witness"] and "target_facing_change" in guard["keep"],
                "Missing side-chain witness")
    for k,t in guard["ca_only"].items():
        errors = [row["fits"][frame].get("anchor_rmsd") for frame in ("global","pocket")]
        expected = None if None in errors else max(errors)<=float(k)
        require(t is expected,"CA comparator mismatch")


def verify_placement(payload, x, y, target, pocket, error, receptor=None):
    if payload["status"]=="unresolved":
        require("projected" not in payload and payload.get("reason"),"Unknown placement")
        return
    require(len(payload["arms"])==len(payload["projected"])==2,"Missing second projection")
    require(receptor is not None,"Missing independent receptor evidence")
    seen=set()
    rebuilt=[]
    for arm,xyz in zip(payload["arms"],payload["projected"]):
        idx = arm["indices"]
        require(idx and not seen.intersection(idx) and len(idx)==len(set(idx)) and
                min(idx)>=0 and max(idx)<len(x) and not pocket[idx].any(),"Invalid support")
        seen.update(idx)
        a,b=x[idx],y[idx]
        u,v=a.mean(0),b.mean(0)
        rot=independent_rotation(a-u,b-v)
        rebuilt.append((target-u)@rot.T+v)
        error("support_A",rebuilt[-1],xyz)
        error("support_matrix",rot,arm["rotation"],1e-8)
        error("support_translation",v-rot@u,arm["translation"])
        error("support_rmsd_A",np.sqrt(np.mean(np.sum(((a-u)@rot.T+v-b)**2,axis=1))),arm["rmsd"])
    spread=float(np.max(np.linalg.norm(rebuilt[0]-rebuilt[1],axis=1)))
    require(spread<=1.,"Inconsistent projection")
    error("projection_spread_A",spread,payload["spread"])
    verify_contacts(payload,rebuilt,receptor,error)


def audit_edge(row, x, y, fixed, pocket, stats, error):
    common = np.isfinite(x).all(1)&np.isfinite(y).all(1)
    n = len(common)
    require(np.array_equal(common,unmask(row["ca_mask"],n)), "Common CA")
    site = pocket&common
    error("distance_A",pdist(y[site])-pdist(x[site]),row["distances"]["delta"])
    for tag,idx in (("global",common),("core",common&~pocket),("pocket",site),("fixed_core",fixed&~pocket)):
        result = row["fits"][tag]
        require(np.array_equal(idx,unmask(result["mask"],n)), "Wrong fit mask")
        if "rotation" not in result:
            stats["limited_frames"]+=1
            continue
        a,b = x[idx],y[idx]
        origin, end = a.mean(0),b.mean(0)
        rot = independent_rotation(a-origin,b-end)
        t = end - rot@origin
        error("matrix",rot,result["rotation"],1e-8)
        error("translation_A",t,result["translation"])
        error("anchor_rmsd_A",np.sqrt(np.mean(((a@rot.T+t-b)**2).sum(1))),result["anchor_rmsd"])
        error("inverse_A",(a@rot.T+t-t)@rot,a)
        if np.any(site):
            d=y[site]-(x[site]@rot.T+t)
            error("pocket_rmsd_A",np.sqrt(np.mean((d**2).sum(1))),result["pocket_rmsd"])
            error("pocket_shift_A",d.mean(0),result["pocket_shift"])
        if tag=="fixed_core" and np.any(fixed&pocket):
            z=fixed&pocket
            error("fixed_A",y[z]-(x[z]@rot.T+t),row["fixed"]["vectors"])
        stats["frames"]+=1


def selection(args, config):
    subset = getattr(args, "subset", "first8")
    tag, start, count = {"remaining132": ("remaining132.ids",8,132),
                         "first8": ("first8.ids",0,8),
                         "holdout60": ("sites.ids",0,60)}[subset]
    expected = "holdout_after_freeze" if subset=="holdout60" else "development"
    purposes = [subset] + (["DEVELOPMENT_FIRST_EIGHT"] if subset=="first8" else [])
    require(config["purpose"] in purposes and config["manifest"]==args.manifest_pin,"Split identity")
    if subset=="holdout60":
        require(config.get("freeze") and config["freeze"]==args.freeze_pin, "Unfrozen holdout")
    root = args.development
    checked(root/"manifest.json",args.manifest_pin)
    manifest=json.loads((root/"manifest.json").read_bytes())
    require(manifest["scope"]==expected and manifest["state"]=="PANEL_ONLY" and
            config["pilot"]==manifest["files"][tag],"Wrong panel")
    checked(root/"panel.jsonl",manifest["files"]["panel.jsonl"])
    checked(root/tag,config["pilot"])
    cases=[json.loads(x) for x in (root/"panel.jsonl").read_bytes().splitlines()]
    cases=cases[start:start+count]
    ids=[v["sid"] for v in cases]
    require(len(set(ids))==count and ids==(root/tag).read_text().splitlines(),"Site identity")
    return cases


def audit(args):
    path=args.out
    report=json.loads((path/"completed.json").read_bytes())
    config=json.loads((path/"run.json").read_bytes())
    pin=hashlib.sha256(json.dumps(config,sort_keys=True,separators=(",",":")).encode()).hexdigest()
    require(report["config"]==pin,"Result/config mismatch")
    cases=selection(args,config)
    require(len(cases)==len(report["files"]) and report["scope"]==config["purpose"], "Receipt count")
    require(not args.report.exists(),"New audit file required")
    checked(args.source,config["input_pins"]["candidate/candidates.sqlite"])
    checked(args.register/"mapping.sqlite",config["input_pins"]["register/mapping.sqlite"])
    checked(args.register/"chains.sqlite",config["input_pins"]["register/chains.sqlite"])
    work = [(args,config,pin,i,case,item) for i,(case,item) in enumerate(zip(cases,report["files"]),1)]
    require(all(0<=w[5].get("original_workers",0)<=8 for w in work) and
            sum(w[5].get("original_workers",0) for w in work)<=min(48,config.get("extra",0)),
            "Unexpected reader concurrency")
    work.sort(key=lambda job:-(job[4]["edges"]+80*job[5].get("source_mib",0)))
    stats,eps,summary=Counter(),Counter(),{}
    jobs=getattr(args,"jobs",1)
    with ProcessPoolExecutor(jobs,mp_context=multiprocessing.get_context("spawn")) as pool:
        for i,counts,delta,record in pool.map(audit_site,work):
            stats.update(counts)
            for k,v in delta.items():
                eps[k]=max(eps[k],v)
            summary[i]=record
    for key,name in [("records","records"),("HA","holo_apo"),("AA","apo_apo"),
                     ("symmetric_check","symmetric_checks")]:
        require(stats[key]==report["totals"].get(name,0),"Invalid count "+key)
    result=dict(config=pin,counts=dict(stats),max_error=dict(eps),sites=[summary[k] for k in sorted(summary)])
    dump(args.report,result)
    print(stats,eps)


def errors(eps):
    def error(key,a,b,limit=1e-6):
        require(np.shape(a)==np.shape(b),"Shape "+key)
        diff=float(np.max(np.abs(np.asarray(a)-b),initial=0.))
        require(diff<=limit,f"Independent {key}: {diff}")
        eps[key]=max(eps[key],diff)
    return error


def read_apo_set(job):
    args, f, keys, guarded = job
    stats,eps,point=Counter(),Counter(),{}
    error=errors(eps)
    with closing(readonly(args.source)) as c, closing(readonly(args.register/"mapping.sqlite")) as db, \
            closing(readonly(args.register/"chains.sqlite")) as seq, closing(readonly(f)) as rd:
        def get(kind,key):
            record=rd.execute("select payload from data where kind=? and key=?",(kind,key)).fetchone()
            require(record, "Missing "+kind)
            return unpack(record[0])
        source,root=get("source","H"),get("state","H")
        layout=source["layout"]
        pocket=np.zeros(len(layout["names"]),bool)
        pocket[layout["pocket"]]=True
        ref=np.full((len(pocket),3),np.nan)
        ref[root["ca_index"]]=root["ca"]
        for key,row in keys:
            state=get("state",key)
            require(state["key"]==key and state["source_sha"]==row[5],"Apo source")
            filename,eid,corr=c.execute("""select path,p.exp_id,correspondence from pair p join asset a
                on p.source_id=a.fid join relation using(pid) join assignment using(aid)
                where p.pid=? and qualified_no=?""",row[:2]).fetchone()
            require(dict(json.loads(corr))=={k:v["instance"] for k,v in state["chains"].items()},
                    "Wrong assigned copy")
            require(all((v["assembly"],v["model"])==(row[6],row[7]) for v in state["chains"].values()),
                    "Wrong model or assembly")
            src=read_source(filename,row[5],row[6],row[7])
            auth,positions,q=atom_source(filename,row[5],row[7])[4:]
            contact_check(source,state,get("HA",key),src,error,stats)
            point[key]=check_positions(layout,state,src,root,db,seq,stats,error,eid,(positions,q))
            if guarded:
                observation=get("placement",key)
                require(observation["key"]==key,"Projection identity")
                if "projected" in observation:
                    require(observation.get("members")==[t[0] for t in source["target"]["atoms"]],
                            "Inconsistent projected member keys")
                receptor=raw_receptor(src,state,auth)
                verify_placement(observation,ref,point[key],np.array(source["target"]["xyz"]),
                                 pocket,error,receptor)
                stats["placements"]+=1
                stats["contact_witnesses"]+=len(observation.get("contacts",[]))
    return point,stats,eps


def audit_site(job):
    args,config,pin,i,case,item=job
    path=args.out
    c=readonly(args.source)
    db=readonly(args.register/"mapping.sqlite")
    seq=readonly(args.register/"chains.sqlite")
    stats,eps,summary=Counter(),Counter(),[]
    error=errors(eps)
    with closing(c), closing(db), closing(seq):
        f=path/f"site{i:02}.sqlite"
        checked(f,item["sha256"])
        require(item["key"]==case["sid"] and item["config"]==pin,"Site/config mismatch")
        with closing(readonly(f)) as rd:
            def rows(kind):
                for k,b in rd.execute("select key,payload from data where kind=? order by key",(kind,)):
                    yield k,unpack(b)
            source=dict(rows("source"))["H"]
            root=dict(rows("state"))["H"]
            require(source["sid"]==case["sid"],"Wrong state")
            layout=source["layout"]
            pocket=np.zeros(len(layout["names"]),bool)
            pocket[layout["pocket"]]=True
            point={}
            guarded="triplet_motion_guard.py" in config["code"]
            seen_placements=set()
            eligible={f"{p[0]}.{p[1]}":p for p in case["eligible"]}
            base=[f"{a}.{b}" for a,b in case["base"]]
            meta=dict(rows("relation"))
            require(meta.keys()==eligible.keys(),"Missing relationship")
            for k,v in eligible.items():
                require([meta[k][s] for s in ("pid","qualified_no","record_no","apo_pdb","apo_revision",
                        "apo_sha","apo_assembly","apo_model","cid","aid","mid","receipt_sha","flags","base_no")]
                        ==v and meta[k]["restriction"]==case["restriction"],"Metadata mismatch")
            expected={k for k,r in eligible.items() if not r[-2]&255}
            extra=expected-set(base)
            require(set(k for k,t in rows("reuse"))==extra,"Reuse set")
            stats["records"]+=len(eligible)
            holo_eid,identity=c.execute("select exp_id,identity_json from holo where sid=?",(case["sid"],)).fetchone()
            require(source["identity"]==json.loads(identity),"Holo instance definition")
            require({k for k, in rd.execute("select key from data where kind='state'")}==expected|{"H"},
                    "State membership")
            require(root["key"]=="H" and root["source_sha"]==case["holo_sha"],"Holo source")
            a,m=source["identity"]["assembly"],source["identity"]["model_scope"][0]
            raw_holo=read_source(case["source_file"],case["holo_sha"],a,m)
            inventory=atom_source(case["source_file"],case["holo_sha"],m)[5:]
            require(all(k==chain["instance"] for k,chain in root["chains"].items()),"Holo copy")
            require(set(root["chains"])==set(x[0] for x in source["identity"]["binding_instances"]),
                    "Holo chain set")
            target=source["target"]
            require([v["identity"] for v in target["members"]]==source["identity"]["target_residue_instances"]
                    and len(target["atoms"])==len(target["xyz"]),"Incomplete target")
            for tag,p in zip(target["atoms"],target["xyz"]):
                member=target["members"][tag[0]]["identity"]
                _,r,t=raw_holo[0][member[0]]
                atom=raw_holo[2][tag[4]]
                require((atom[0],atom[2],atom[3],atom[4])==(member[1],member[6],tag[1],tag[2] or "."),
                        "Target atom")
                element,q=inventory[1][tag[4]]
                require(element==tag[3] and abs(q-tag[5])<1e-6 and (q>=.5)==(tag[5]>=.5),"Target quality")
                error("target_A",r@atom[-1]+t,p)
                stats["target_atoms"]+=1
            point["H"]=check_positions(layout,root,raw_holo,root,db,seq,stats,error,holo_eid,inventory)
            def collect(result):
                positions,counts,delta=result
                require(not point.keys() & positions.keys(),"Redundant audit shard")
                point.update(positions)
                stats.update(counts)
                if guarded:
                    seen_placements.update(positions)
                for k,v in delta.items():
                    eps[k]=max(eps[k],v)
            pairs=defaultdict(list)
            for key,row in eligible.items():
                if key in expected:
                    pairs[row[0]].append((key,row))
            count=min(len(pairs), item.get("original_workers",0))
            groups=list(pairs.values())
            if count>1:
                with ProcessPoolExecutor(count,mp_context=multiprocessing.get_context("spawn")) as pool:
                    for result in pool.map(read_apo_set,[(args,f,g,guarded) for g in groups]):
                        collect(result)
            else:
                collect(read_apo_set((args,f,[p for g in groups for p in g],guarded)))
            require(point.keys()==expected|{"H"},"State set")
            diagnostic={k for k,r in eligible.items() if r[-2]&255==1}
            for key,record in rows("local_control"):
                diagnostic.remove(key)
                check_local_control(record,source,case,eligible[key],c,raw_holo,error,stats)
            require(not diagnostic,"Absent consensus controls")
            fixed=np.logical_and.reduce([np.isfinite(x).all(1) for x in point.values()])
            require(np.array_equal(fixed,unmask(source["fixed_mask"],len(fixed))),"Fixed mask")
            flags=Counter()
            if guarded:
                require({k for k, in rd.execute("select key from data where kind='placement'")}==
                        seen_placements==expected,"Projection keys")
            for kind,keys in [("HA",expected),("AA",{a+"|"+b for a,b in combinations(base,2)}),
                              ("symmetric_check",extra)]:
                if guarded:
                    tag="guard_"+("symmetric" if kind=="symmetric_check" else kind)
                    require({k for k, in rd.execute("select key from data where kind=?",(tag,))}==keys,
                            "Guard keys disagree")
                for k,row in rows(kind):
                    keys.remove(k)
                    if kind=="symmetric_check":
                        a,b=k,f"{eligible[k][0]}.{eligible[k][-1]}"
                    else:
                        a,b=("H",k) if kind=="HA" else k.split("|")[::-1]
                    require((row["source"],row["target"])==(a,b),"Edge direction")
                    audit_edge(row,point[a],point[b],fixed,pocket,stats,error)
                    if guarded:
                        payload=rd.execute("select payload from data where kind=? and key=?",(tag,k)).fetchone()
                        verify_decision(unpack(payload[0]),row)
                        stats["guarded"]+=1
                    stats[kind]+=1
                    if kind=="HA":
                        flags.update(row["flags"])
                        flags.update([row["space"]["status"]])
                require(not keys,"Missing edge")
            summary.append(dict(pdb=case["pdb"],flags=dict(flags)))
        print(i,case["pdb"],stats["frames"],flush=True)
    return i,dict(stats),dict(eps),summary[0]


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for arg in ("source","register","development","out","report"):
        p.add_argument("--"+arg,type=Path,required=True)
    p.add_argument("--manifest-pin",required=True)
    p.add_argument("--subset",choices=["first8","remaining132","holdout60"],default="first8")
    p.add_argument("--freeze-pin")
    p.add_argument("--jobs",type=int,choices=range(1,33),default=1)
    audit(p.parse_args())
