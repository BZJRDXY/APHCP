"""Sparse reuse edges. No merging across sites, observations or eligibility boundaries."""
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
from itertools import groupby
import json
import math
from pathlib import Path
import time
import zlib

from triplet_project import compact, fingerprint, read_json
from triplet_redundancy import begin_db, finish
from triplet_sources import checked, digest, dump, readonly, require


def source(args, name, pin):
    report = json.loads((args.out / (name + ".json")).read_bytes())
    path = args.out / (name + ".sqlite")
    require(report["input_sha"] == pin, "Wrong input to " + name)
    checked(path, report["sha256"])
    return readonly(path)


def operations(args, pin):
    ops = defaultdict(list)
    all_keys = set()
    for name in ("operators", "cross"):
        db = source(args, name, pin)
        for eid, asm, m, n, cnt, payload in db.execute(
                "select eid,assembly,model,populated,certified,payload from symmetry order by eid,assembly,model"):
            key = eid, asm, m
            if name == "operators":
                all_keys.add(key)
            else:
                require(key in all_keys, "Foreign assembly")
            if not cnt:
                continue
            actions = json.loads(zlib.decompress(payload))
            require(cnt == len(actions), "Action count")
            for act in actions:
                mp = act["mapping"]
                require(len(mp) == len(set(mp.values())) == n and act["error_bound_A"] < .001, "Image")
                act.setdefault("to", asm)
                require((act["to"] == asm) == (name == "operators"), "Action scope")
                ops[key].append(act)
        db.close()
    return dict(ops), all_keys


SCHEMA = """
create table action(eid integer, assembly text, model integer, op integer, target_assembly text,
    payload blob not null, primary key(eid,assembly,model,op)) without rowid;
create table receptor(cid integer primary key, base integer not null, op integer not null);
create table holo_pose(hid integer primary key, base integer not null, op integer not null, deviation real);
create table pair_geometry(pid integer not null, qualified_no integer not null, base_no integer not null,
    op integer not null, reason integer not null, primary key(pid,qualified_no)) without rowid;
create table same_payload(fid integer primary key, base integer not null);
"""


def file_edges(args, db, pin):
    src = source(args, "payloads", pin)
    rows = src.execute("""select fid,first_value(fid) over(
        partition by kind,payload order by packed,fid) as base from content""")
    db.executemany("insert into same_payload values(?,?)", ((f,b) for f,b in rows if f != b))
    src.close()


def receptor_edges(c, db, ops):
    data = {cid: (e, a, m, tuple(json.loads(ch))) for cid,e,a,m,ch in c.execute("select * from chain_set")}
    index = {value:key for key,value in data.items()}
    require(len(data) == len(index), "Repeated receptor key")
    bases = set()
    for cid, (e, a, m, chains) in sorted(data.items()):
        if cid in bases:
            continue
        for oi, act in enumerate(ops.get((e, a, m), [])):
            dest = tuple(sorted(act["mapping"][x] for x in chains))
            other = index.get((e, act["to"], m, dest))
            if other is not None and other > cid and other not in bases:
                db.execute("insert into receptor values(?,?,?)", (other, cid, oi))
                bases.add(other)
    return data


def pose_key(row, action=None):
    e, identity, chemistry, role, layer, _ = row
    mp = action["mapping"] if action else {}
    def image(member):
        return mp[member[0]] if action else member[0]
    # Operator serials may differ, but the actual member, author identifiers and
    # all subchains must match under this one full-assembly action.
    return (e, action["to"] if action else identity["assembly"], tuple(identity["model_scope"]),
            identity["altloc_scope"], chemistry, role, layer,
            tuple(sorted((image(b), b[1]) for b in identity["binding_instances"])),
            tuple(sorted((image(t), t[1], *t[3:]) for t in identity["target_residue_instances"])))


def atom_map(members, mapping=None):
    out = {}
    for t in members:
        inst = mapping[t["instance"]] if mapping else t["instance"]
        for atom in t["observed_heavy_atoms"]:
            k = (inst, t["component"], t["author_chain"], t["author_seq"], atom["name"],
                 atom["element"], atom["altloc"], atom["occupancy"])
            if k in out:
                return None
            out[k] = atom["xyz"]
    return out


def pose_distance(left, right, action):
    a, b = atom_map(left, action["mapping"]), atom_map(right)
    if not a or not b or a.keys() != b.keys():
        return None
    rot, vec = action["rotation"], action["translation"]
    out = 0.0
    for k, v in a.items():
        moved = [sum(r[j] * v[j] for j in range(3)) + t for r,t in zip(rot,vec)]
        err = math.dist(moved, b[k])
        if not math.isfinite(err):
            return None
        out = max(out, err)
    return out


def holo_edges(c, db, ops, workers):
    data = {h: (e,json.loads(i),ch,role,layer,sha) for h,e,i,ch,role,layer,sha in
            c.execute("select hid,exp_id,identity_json,chemistry,role,layer,member_sha from holo")}
    by_key = defaultdict(list)
    for hid, row in data.items():
        by_key[pose_key(row)].append(hid)
    todo, required = [], set()
    for hid, row in sorted(data.items()):
        e, i = row[:2]
        require(len(i["model_scope"]) == 1, "Unexpected multi-model Holo")
        for op, act in enumerate(ops.get((e, i["assembly"], i["model_scope"][0]), [])):
            for other in by_key.get(pose_key(row, act), []):
                if other > hid:
                    todo.append((hid, other, op, act))
                    required.update([hid,other])
    # Re-read actual target atom coordinates, not just the membership key.
    def load(row):
        hid, d, pdb, pin, record = row
        r = read_json(Path(d) / (pdb+".verified.json"), pin.hex())[0]["records"][record]
        members = r["holo_target_members"]
        require(fingerprint(members) == data[hid][-1].hex(), "Unexpected target evidence")
        return hid, members
    q = """select h.hid,h.receipt_dir,e.pdb,p.receipt_sha,r.record_no
        from pair p join holo h using(hid) join experiment e on e.eid=p.exp_id
        join relation r using(pid) where first_pair=1 and qualified_no=0"""
    with ThreadPoolExecutor(max_workers=workers) as pool:
        coords = dict(pool.map(load, (r for r in c.execute(q) if r[0] in required)))
    require(required == coords.keys(), "Missing target readback")
    used = set()
    failed = 0
    for hid, other, op, act in todo:
        if hid in used or other in used:
            continue
        err = pose_distance(coords[hid], coords[other], act)
        if err is not None and err + 1.e-9 < .001:
            db.execute("insert into holo_pose values(?,?,?,?)", (other, hid, op, err))
            used.add(other)
        else:
            failed += 1
    return dict(exact_same_key=len(data)-len(by_key), candidates=len(todo), atom_witnesses=len(required),
                rejected_geometry=failed, shared=len(used))


def normalize(rows):
    # Retain residue numbering, components and Holo side. The candidate instance
    # is supplied by the separately compared ordered correspondence.
    return tuple(sorted((r[0], *r[1:4], *r[5:]) for r in rows))


def iterate_pairs(c):
    query = """select r.pid,r.qualified_no,r.cid,r.aid,r.mid,r.annotation,r.resolution,r.r_free,
        h.layer from relation r join pair p using(pid) join holo h using(hid) order by r.pid,r.qualified_no"""
    for pid, items in groupby(c.execute(query), lambda x: x[0]):
        yield pid, list(items)


def project_edges(rows, chains, assignment, ops, maps):
    if len(rows) == 1:
        return [], 0, 0
    lookup = {}
    for row in rows:
        _, n, cid, aid = row[:4]
        eid, assembly, model, _ = chains[cid]
        k = assembly, model, assignment[aid]
        require(k not in lookup, "Ambiguous assignment within pair")
        lookup[k] = row
    edges, held = [], set()
    different_map, different_annotation = 0, 0
    for row in rows:
        pid, n, cid, aid, mid = row[:5]
        if n in held:
            continue
        eid, assembly, model, _ = chains[cid]
        for op, act in enumerate(ops.get((eid, assembly, model), ())):
            image = tuple((x, act["mapping"][y]) for x,y in assignment[aid])
            target = lookup.get((act["to"], model, image))
            if target is None or target[1] <= n or target[1] in held:
                continue
            if target[4] != mid and maps(target[4]) != maps(mid):
                different_map += 1
                continue
            if target[5:8] != row[5:8]:
                different_annotation += 1
                continue
            # 1 same receptor set permutation, 2 distinct sets, 3 different assemblies.
            reason = 3 if assembly != act["to"] else (1 if cid == target[2] else 2)
            edges.append((pid, target[1], n, op, reason))
            held.add(target[1])
    return edges, different_map, different_annotation


def assignments(c):
    return {i: tuple(sorted(map(tuple,json.loads(corr)))) for i,corr in
            c.execute("select aid,correspondence from assignment")}


def measure(c, db, chains, ops):
    ass = assignments(c)
    @lru_cache(maxsize=500000)
    def maps(mid):
        return normalize(json.loads(c.execute("select residues from residue_map where mid=?", (mid,)).fetchone()[0]))
    stat = defaultdict(Counter)
    for pid, rows in iterate_pairs(c):
        category = rows[0][-1]
        counts = stat[category]
        counts["pairs"] += 1
        counts["rows"] += len(rows)
        if len(rows)>1:
            groups = Counter(r[2] for r in rows)
            counts["permutation_extras"] += len(rows)-len(groups)
            counts["permutation_groups"] += sum(1 for n in groups.values() if n>1)
            counts["pairs_with_permutations"] += int(len(groups)!=len(rows))
            if category == "ordinary":
                labels = set()
                same = set()
                for r in rows:
                    _, assembly, model, names = chains[r[2]]
                    require(len(names) == 1, "Unexpected ordinary chain count")
                    key = model, names[0].split(".",1)[1]
                    labels.add(key)
                    same.add((assembly,key))
                counts["same_label_same_assembly_extras"] += len(rows)-len(same)
                counts["same_label_cross_assembly_extras"] += len(same)-len(labels)
        edges, mismatch, annot = project_edges(rows, chains, ass, ops, maps)
        if edges:
            db.executemany("insert into pair_geometry values(?,?,?,?,?)", edges)
        counts["map_disagreements"] += mismatch
        counts["annotation_disagreements"] += annot
        counts["geometry_reuse"] += len(edges)
        counts["reuse_pairs"] += int(bool(edges))
        for edge in edges:
            counts[("unused","permutation","same_assembly","cross_assembly")[edge[-1]]] += 1
        if pid % 100000 == 0:
            print("pairs", pid, sum(v["geometry_reuse"] for v in stat.values()), flush=True)
    return dict(stat)


def group(args, pin):
    start = time.monotonic()
    c = readonly(args.database)
    ops, all_keys = operations(args,pin)
    path = args.out / "groups.building"
    db = begin_db(path, SCHEMA)
    db.executemany("insert into action values(?,?,?,?,?,?)",
                   ((*k, i, a["to"], zlib.compress(compact(a).encode(), 2))
                    for k, actions in ops.items() for i,a in enumerate(actions)))
    file_edges(args, db, pin)
    chains = receptor_edges(c, db, ops)
    require(all(v[:3] in all_keys for v in chains.values()), "Missing assembly")
    print("receptor", db.execute("select count(*) from receptor").fetchone()[0], flush=True)
    poses = holo_edges(c, db, ops, args.workers)
    print("holo", poses, flush=True)
    stats = measure(c, db, chains, ops)
    n = db.execute("select count(*) from receptor").fetchone()[0]
    counts = {t:db.execute(f"select count(*) from {t}").fetchone()[0] for t in
              ("same_payload", "action", "receptor", "holo_pose", "pair_geometry")}
    c.close()
    finish(db,path,dict(input_sha=pin,seconds=round(time.monotonic()-start,3),
                        layers=stats,poses=poses,counts=counts,base_chain_sets=len(chains)-n))


def verify(args, pin):
    from triplet_validate_reuse import audit
    audit(args, pin)
