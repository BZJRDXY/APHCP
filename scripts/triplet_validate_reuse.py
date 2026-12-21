"""Validate proposed geometry reuse without changing existing observations."""
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
import gzip
from itertools import islice
import json
import os
from pathlib import Path
import time
import zlib

import gemmi
import numpy as np

from triplet_groups import operations, source
from triplet_redundancy import sha
from triplet_sources import digest, dump, readonly, require


def physical(args, pin):
    start = time.monotonic()
    src = source(args, "payloads", pin)
    c = readonly(args.database)
    files = {fid: (kind, payload, packed) for fid, kind, packed, payload in
             src.execute("select fid,kind,packed,payload from content")}
    src.close()
    def stat(row):
        fid, path = row
        kind, payload, packed = files[fid]
        st = os.stat(path)
        require(st.st_size == packed, "Changed file size " + path)
        return kind, payload, (st.st_dev,st.st_ino), st.st_blocks*512, st.st_nlink
    objs = defaultdict(dict)
    inode_count = Counter()
    stats = defaultdict(Counter)
    jobs = ((fid,p) for fid,p in c.execute("select fid,path from asset order by fid") if fid in files)
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        while batch := list(islice(jobs, 4096)):
            for kind, payload, inode, allocated, links in pool.map(stat, batch):
                stats[kind]["paths"] += 1
                stats[kind]["path_allocated"] += allocated
                objs[kind,payload][inode] = allocated
                inode_count[kind,inode] += 1
                if links > 1:
                    stats[kind]["links_gt_one"] += 1
    c.close()
    for (kind,_), by_inode in objs.items():
        stats[kind]["inodes"] += len(by_inode)
        stats[kind]["allocated"] += sum(by_inode.values())
        stats[kind]["one_per_content"] += min(by_inode.values())
    require(len(inode_count) == sum(v["inodes"] for v in stats.values()), "One inode, multiple contents")
    require(len(files) == sum(v["paths"] for v in stats.values()), "Incomplete paths")
    result = dict(input_sha=pin, by_kind=stats, seconds=round(time.monotonic() - start, 2))
    dump(args.out/"physical.json", result)
    print(result)


def coordinates(model):
    blocks = defaultdict(list)
    for chain in model:
        for residue in chain:
            blocks[residue.subchain].extend(atom.pos.tolist() for atom in residue)
    return {k:np.asarray(v,dtype=float) for k,v in blocks.items() if v}


def transforms(st, asm, valid):
    counts, result = Counter(), {}
    for g in next(a for a in st.assemblies if a.name == asm).generators:
        for t in g.operators:
            for sub in g.subchains:
                counts[sub] += 1
                if sub in valid:
                    result[f"{counts[sub]}.{sub}"] = (sub, np.array(t.transform.mat.tolist()),
                                                        np.array(t.transform.vec.tolist()))
    return result


def atom_test(args):
    path, pin, jobs = args
    raw = Path(path).read_bytes()
    require(sha(raw) == pin, "Original changed")
    if raw[:2] == b"\x1f\x8b":
        raw = gzip.decompress(raw)
    st = gemmi.make_structure_from_block(gemmi.cif.read_string(raw).sole_block())
    sg = st.find_spacegroup()
    box = np.array(st.cell.orth.mat.tolist())
    op_index = {o.triplet():st.cell.op_as_transform(o) for o in sg.operations()}
    positions, assemblies, worst, n, count = {}, {}, 0., 0, 0
    for asm, model, acts in jobs:
        if model not in positions:
            positions[model] = coordinates(next(m for m in st if m.num==model))
        xyz = positions[model]
        for action in acts:
            dest, permutation = action["to"], action["mapping"]
            for key in ((asm,model),(dest,model)):
                if key not in assemblies:
                    assemblies[key] = transforms(st,key[0],xyz)
            first, second = assemblies[asm,model], assemblies[dest,model]
            require(first.keys() == permutation.keys() and second.keys() == set(permutation.values())
                    and len(first)==len(second), "Non-bijective image")
            triplet, shift = action["crystal"]
            lattice = op_index[triplet]
            rot = np.array(lattice.mat.tolist())
            vec = np.array(lattice.vec.tolist()) + box @ shift
            require(np.allclose(rot,action["rotation"],rtol=0,atol=1e-12) and
                    np.allclose(vec,action["translation"],rtol=0,atol=1e-12) and
                    abs(np.linalg.det(rot)-1) < 1e-6, "Incorrect deposited crystal operation")
            err = 0.
            for key, target in permutation.items():
                sub, a, b = first[key]
                same, c, d = second[target]
                require(same == sub, "Image switches deposited label")
                # All atoms of the same deposited subchain, all alternates, waters and ions.
                left, right = (xyz[sub] @ a.T + b) @ rot.T + vec, xyz[sub] @ c.T + d
                delta = left - right
                mx = float(np.sqrt(np.einsum("ij,ij->i",delta,delta).max()))
                require(mx < .001 and mx <= action["error_bound_A"] + 1.e-9,
                        f"Atom image error {st.name} {asm} {dest} {key} {target} {triplet} {mx} {action['error_bound_A']}")
                err = max(err, mx)
                n += len(left)
            count += 1
            worst = max(worst, err)
    return count, n, worst


def atoms(args, pin):
    start = time.monotonic()
    ops, _ = operations(args, pin)
    by_eid = defaultdict(list)
    for (eid, asm, m), actions in ops.items():
        by_eid[eid].append((asm, m, actions))
    c = readonly(args.database)
    todo = []
    for eid, path, expected in c.execute("""select e.eid,a.path,e.sha from experiment e
            join (select exp_id,min(fid) as fid from (select exp_id,source_id fid from pair union all
              select exp_id,source_id fid from holo) group by exp_id) f on f.exp_id=e.eid
            join asset a on a.fid=f.fid order by a.path"""):
        if eid in by_eid:
            todo.append((path,expected,by_eid.pop(eid)))
    require(not by_eid, "No source")
    c.close()
    count, n, maximum = 0,0,0.
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for i,(k,size,mx) in enumerate(pool.map(atom_test,todo,chunksize=8)):
            count += k
            n += size
            maximum = max(mx,maximum)
            if i%1000==0:
                print("originals",i,"actions",count,"atom checks",n, flush=True)
    require(count == sum(len(v) for v in ops.values()), "Action coverage")
    result = dict(input_sha=pin, originals=len(todo), actions=count, atom_checks=n,
                  action_shas={k:digest(args.out/(k+".sqlite"))[0] for k in ("operators","cross")},
                  max_error_A=maximum, seconds=round(time.monotonic()-start,3))
    dump(args.out/"atoms.json", result)
    print(result)


def validate_poses(c, db, opmap):
    data = {hid:(eid,json.loads(identity),chemistry,role,layer) for hid,eid,identity,chemistry,role,layer in
            c.execute("select hid,exp_id,identity_json,chemistry,role,layer from holo")}
    ids, bases = set(), set()
    peak = 0.
    for hid, base, op, err in db.execute("select * from holo_pose"):
        require(base < hid and err + 1.e-9 < .001, "Invalid Holo pose group")
        ids.add(hid)
        bases.add(base)
        e,i,*props = data[base]
        u,j,*other = data[hid]
        require((e,props,i["model_scope"],i["altloc_scope"]) == (u,other,j["model_scope"],j["altloc_scope"]),
                "Different target scope")
        act = opmap[e,i["assembly"],i["model_scope"][0]][op]
        require(act["to"] == j["assembly"], "Holo assembly")
        for field in ("target_residue_instances","binding_instances"):
            left = sorted([act["mapping"][t[0]],t[1],*t[3:]] for t in i[field])
            right = sorted([t[0],t[1],*t[3:]] for t in j[field])
            require(left == right, "Holo instance")
        peak = max(peak,err)
    require(not (ids & bases), "Indirect Holo group")
    return dict(shared=len(ids), max_observed_target_error_A=peak, base_count=len(data)-len(ids))


def validate_chains(c, db, opmap):
    data = {cid: (e, a, m, tuple(json.loads(ch))) for cid,e,a,m,ch in c.execute("select * from chain_set")}
    bases, ids = set(), set()
    cross = 0
    for cid, base, op in db.execute("select * from receptor"):
        e,a,m,names = data[base]
        act = opmap[e,a,m][op]
        require(base < cid and (e,act["to"],m,tuple(sorted(act["mapping"][n] for n in names))) ==
                data[cid], "Receptor reconstruction")
        ids.add(cid)
        bases.add(base)
        cross += int(a != act["to"])
    require(not ids & bases, "Indirect receptor group")
    return data, dict(shared=len(ids), cross_assembly=cross, base_count=len(data)-len(ids))


def restore_map(rows, image):
    """Retain Holo side, author ids, components and deposited sequence ids."""
    out = []
    for row in rows:
        h, hi, ha, hc, a, ai, aa, ac = row
        out.append((h, hi, ha, hc, image[a] if a else None, ai, aa, ac))
    return sorted(out)


def validate_pairs(c, db, opmap, chains):
    from functools import lru_cache
    from itertools import groupby
    from triplet_groups import assignments
    ass = assignments(c)
    @lru_cache(maxsize=250000)
    def mapped(mid):
        return json.loads(c.execute("select residues from residue_map where mid=?", (mid,)).fetchone()[0])
    query = """select r.pid, r.qualified_no, r.cid,r.aid,r.mid,r.annotation,r.resolution,r.r_free,h.layer
        from relation r join pair p using(pid) join holo h using(hid) order by r.pid,r.qualified_no"""
    stream = iter(db.execute("select * from pair_geometry order by pid,qualified_no"))
    edge = next(stream,None)
    metrics = defaultdict(Counter)
    by_class = defaultdict(Counter)
    for pid, sub in groupby(c.execute(query),lambda v:v[0]):
        rows = list(sub)
        layer = rows[0][-1]
        mt = metrics[layer]
        mt["rows"] += len(rows)
        mt["pairs"] += 1
        reductions = {}
        categories = Counter()
        if len(rows) > 1:
            require(len(set(row[3] for row in rows)) == len(rows), "Repeated assignment")
        while edge is not None and edge[0] == pid:
            _,num,base,op,reason = edge
            require(0 <= base < num < len(rows) and base not in reductions, "Invalid representative")
            left, right = rows[base], rows[num]
            require((left[1],right[1]) == (base,num) and left[5:8]==right[5:8], "Observation metadata")
            e, a, m, _ = chains[left[2]]
            f, b, n, _ = chains[right[2]]
            action = opmap[e,a,m][op]
            image = action["mapping"]
            require((e,action["to"],m)==(f,b,n), "Version/model mismatch")
            require(tuple((x,image[y]) for x,y in ass[left[3]]) == ass[right[3]], "Receptor assignment")
            require(restore_map(mapped(left[4]),image)==sorted(map(tuple,mapped(right[4]))), "Pocket")
            require(reason == (3 if a != b else (1 if left[2] == right[2] else 2)), "Reason")
            mt["edges"] += 1
            reductions[num] = base
            categories[reason] += 1
            edge = next(stream,None)
        mt["remaining"] += len(rows)-len(reductions)
        mt["pairs_with_edges"] += int(bool(reductions))
        # Count the overlap through common bases. A repeated set may be related to
        # a base on a third set. Raw reason=1 alone undercounts these permutations.
        if len(rows) > 1:
            part, across = defaultdict(list), defaultdict(list)
            for row in rows:
                cid, i = row[2], row[1]
                _,asm,model,chain_names = chains[cid]
                base = reductions.get(i,i)
                part[cid].append(base)
                if layer == "ordinary":
                    across[model,chain_names[0].split(".",1)[1]].append((asm,base))
            for group in part.values():
                if len(group)>1:
                    mt["permutation_extras"] += len(group)-1
                    mt["shared_permutations"] += len(group)-len(set(group))
            if layer == "ordinary":
                for group in across.values():
                    # Strict partition by assembly first; count cross-assembly links only after that.
                    n_asm = len({i for i,_ in group})
                    n_classes = len(set(group))
                    n_all = len({j for _,j in group})
                    mt["within_total"] += len(group)-n_asm
                    mt["within_saved"] += len(group)-n_classes
                    mt["cross_total"] += n_asm-1
                    mt["cross_saved"] += n_classes-n_all
            by_class[layer].update(categories)
    require(edge is None, "Unmatched action")
    return dict(metrics),dict(by_class)


def audit(args, pin):
    start = time.monotonic()
    c = readonly(args.database)
    db = source(args,"groups",pin)
    content = source(args,"payloads",pin)
    opmap,keys = operations(args,pin)
    for conn in (db,content):
        require(conn.execute("pragma integrity_check").fetchall()==[("ok",)], "Damaged index")
    require(db.execute("select count(*) from action").fetchone()[0] == sum(map(len,opmap.values())),
            "Action coverage")
    for e,a,m,i,b,payload in db.execute("select * from action"):
        act = opmap[e,a,m][i]
        require(act["to"] == b and json.loads(zlib.decompress(payload)) == act, "Stored transform")
    physical_result = json.loads((args.out/"physical.json").read_bytes())
    atom_result = json.loads((args.out/"atoms.json").read_bytes())
    require(physical_result["input_sha"] == atom_result["input_sha"] == pin and
            atom_result["action_shas"] == {k:digest(args.out/(k+".sqlite"))[0] for k in ("operators","cross")} and
            atom_result["actions"] == sum(map(len,opmap.values())) and atom_result["max_error_A"] < .001,
            "Unverified operations")
    content_id = {fid:(kind,payload) for fid,kind,payload in content.execute("select fid,kind,payload from content")}
    base = dict(db.execute("select fid,base from same_payload"))
    for item,parent in base.items():
        require(parent not in base and content_id[item] == content_id[parent], "File content")
    require(len(content_id)-len(base) == len(set(content_id.values())), "Incomplete shared files")
    require(all((fid in content_id) for fid, in c.execute("""select system_id from holo union
        select assembly_id from holo where assembly_id is not null union select assembly_id from relation""")),
        "Missing referenced content")
    print("payloads",len(content_id),flush=True)
    poses = validate_poses(c,db,opmap)
    chains, receptors = validate_chains(c,db,opmap)
    print(poses,receptors,flush=True)
    metrics, direct = validate_pairs(c,db,opmap,chains)
    report = json.loads((args.out/"groups.json").read_bytes())
    for layer, mt in metrics.items():
        r = report["layers"][layer]
        require((mt["pairs"],mt["rows"],mt["edges"]) == (r["pairs"],r["rows"],r["geometry_reuse"]),
                "Layer totals")
        if layer == "ordinary":
            require(mt["within_saved"]+mt["cross_saved"]==mt["edges"], "Single-chain accounting")
    total = sum(mt["rows"] for mt in metrics.values())
    require(total == c.execute("select count(*) from relation").fetchone()[0] and
            sum(m["edges"] for m in metrics.values())==report["counts"]["pair_geometry"], "Coverage")
    for conn in (c,db,content):
        conn.close()
    require(digest(args.database)[0]==pin, "Candidate list changed")
    refs = {n:digest(args.out/(n+".sqlite")) for n in ("operators","cross","payloads","groups")}
    result = dict(input_sha=pin, path_checks=len(content_id), reused_files=len(base), direct_edges=direct,
                  layers=metrics, poses=poses, receptors=receptors, references=refs, atoms=atom_result,
                  observations=total, remaining=sum(mt["remaining"] for mt in metrics.values()),
                  state="VERIFIED_GEOMETRY_ONLY", seconds=round(time.monotonic()-start,3))
    dump(args.out/"verified.json",result)
    print(result)
