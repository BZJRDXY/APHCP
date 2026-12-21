"""Conservative symmetry certificates for repeated instances of one deposited model."""
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import gzip
import json
import time
import zlib

import gemmi
import numpy as np

from triplet_redundancy import begin_db, finish, sha
from triplet_sources import readonly, require

# Existing APHCP assembly atom verification envelope, in Angstrom.
LIMIT = 0.001
# A mathematical boundary value can round to either side after two transforms.
ROUND_OFF = 1.e-9


def affine(t):
    return np.asarray(t.mat.tolist(), dtype=float), np.asarray(t.vec.tolist(), dtype=float)


def instances(assembly, populated):
    serial = Counter()
    output = {}
    for gen in assembly.generators:
        for op in gen.operators:
            for label in gen.subchains:
                serial[label] += 1
                if label in populated:
                    output[f"{serial[label]}.{label}"] = (label, op.name, affine(op.transform))
    return output


def lattice_operator(st, trial):
    sg = st.find_spacegroup()
    if not sg or not st.cell.is_crystal():
        return None
    g, v = trial
    basis = np.asarray(st.cell.orth.mat.tolist())
    for op in sg.operations():
        r, t = affine(st.cell.op_as_transform(op))
        if np.linalg.norm(r - g) > 1e-5:
            continue
        shift = np.rint(np.linalg.solve(basis, v - t))
        origin = t + basis @ shift
        if np.linalg.norm(origin - v) + ROUND_OFF < LIMIT:
            return (r, origin), [op.triplet(), shift.astype(int).tolist()]
    return None


def whole_image(by_label, transform, radius, destination=None):
    """Bound every atom, including water, alternate locations and non-receptor subchains.

    The same deposited label reuses the same atom table. For each transformed point
    x, error <= ||delta_R||_F * max||x|| + ||delta_t||. No atom subsampling.
    """
    g, v = transform
    if (not np.isfinite(g).all() or not np.isfinite(v).all() or
            abs(np.linalg.det(g) - 1.0) > 1e-6 or
            np.linalg.norm(g.T @ g - np.eye(3)) > 1e-6):
        return None
    image, worst = {}, 0.0
    # Identical sets of generators commonly apply to hundreds of different labels.
    cache = {}
    if destination is None:
        destination = by_label
    if destination.keys() != by_label.keys():
        return None
    for label, entries in by_label.items():
        names, matrices, vectors = entries
        dest, dr, dv = destination[label]
        if len(names) != len(dest):
            return None
        token = matrices.tobytes(), vectors.tobytes(), dr.tobytes(), dv.tobytes()
        if token not in cache:
            rr = g @ matrices
            vv = vectors @ g.T + v
            errors = (np.linalg.norm(rr[:, None] - dr, axis=(2, 3)) * radius
                      + np.linalg.norm(vv[:, None] - dv, axis=2))
            ok = errors + ROUND_OFF < LIMIT
            if not (np.all(ok.sum(axis=1) == 1) and np.all(ok.sum(axis=0) == 1)):
                return None
            cache[token] = np.argmax(ok, axis=1)
            worst = max(worst, float(errors[ok].max()))
        for start, end in zip(names, cache[token]):
            image[start] = dest[end]
    return image, worst


def label_groups(inst):
    grouped = defaultdict(list)
    for key, (label, _, transform) in inst.items():
        grouped[label].append((key, *transform))
    by_label = {}
    for label, entries in grouped.items():
        names, matrices, vectors = zip(*entries)
        by_label[label] = names, np.array(matrices), np.array(vectors)
    return by_label


def symmetries(st, inst, radius, to=None):
    by_label = label_groups(inst)
    target = by_label if to is None else label_groups(to)
    if by_label.keys() != target.keys() or any(len(v[0]) != len(target[k][0]) for k,v in by_label.items()):
        return [], 0
    anchor = min(by_label, key=lambda k: len(by_label[k][0]))
    names, rotations, translations = by_label[anchor]
    base_r, base_t = rotations[0], translations[0]
    kept, assembly_only = [], 0
    # Any global label-preserving symmetry must take this anchor to a member of ref.
    for dest, rot, vec in zip(*target[anchor]):
        if to is None and dest == names[0]:
            continue
        g = rot @ np.linalg.inv(base_r)
        trial = g, vec - g @ base_t
        exact = lattice_operator(st, trial)
        bound = whole_image(by_label, exact[0], radius, target) if exact else None
        if not bound:
            assembly_only += int(whole_image(by_label, trial, radius, target) is not None)
            continue
        image, err = bound
        if image[names[0]] != dest:
            continue
        kept.append(dict(mapping=image, rotation=exact[0][0].tolist(), translation=exact[0][1].tolist(),
                         crystal=exact[1], error_bound_A=err))
    return kept, assembly_only


def source_rows(c, cross=False):
    todo = defaultdict(lambda: defaultdict(set))
    for eid, assembly, model, chains in c.execute("select exp_id,assembly,model,chains from chain_set"):
        todo[eid][assembly, model].update(json.loads(chains))
    for eid, identity in c.execute("select exp_id,identity_json from holo"):
        i = json.loads(identity)
        for model in i["model_scope"]:
            for member in i["binding_instances"] + i["target_residue_instances"]:
                require(member[0].partition(".")[2] == member[1], "Unbound Holo label")
                todo[eid][i["assembly"], model].add(member[0])
    originals = c.execute("""select e.eid,e.pdb,e.sha,a.path from experiment e join
        (select exp_id,min(fid) fid from (select exp_id,source_id fid from pair union all
          select exp_id,source_id fid from holo) group by exp_id) u on e.eid=u.exp_id
        join asset a on a.fid=u.fid order by a.path""")
    for eid, pdb, pin, path in originals:
        requests = dict(todo.pop(eid))
        if not cross or len(requests) > 1:
            yield eid, pdb, pin, path, requests, cross
    require(not todo, "Missing original")


def inspect_one(job):
    eid, pdb, pin, path, requests, cross = job
    with open(path, "rb") as f:
        raw = f.read()
    require(sha(raw) == pin, "Changed original " + pdb)
    data = gzip.decompress(raw) if raw.startswith(b"\x1f\x8b") else raw
    st = gemmi.make_structure_from_block(gemmi.cif.read_string(data).sole_block())
    box = st.calculate_box()
    radius = float(np.linalg.norm(np.maximum(np.abs(box.minimum.tolist()), np.abs(box.maximum.tolist()))))
    require(np.isfinite(radius) and radius > 0, "Invalid coordinate extent " + pdb)
    models = {m.num: m for m in st}
    assemblies = {a.name: a for a in st.assemblies}
    results, pending = [], {}
    for (asm, model), needed in requests.items():
        require(asm in assemblies and model in models, f"Unknown model/assembly {pdb} {asm} {model}")
        populated = {sub.subchain_id() for sub in models[model].subchains()}
        inst = instances(assemblies[asm], populated)
        require(needed <= inst.keys(), f"Missing instance {pdb} {asm} {needed - inst.keys()}")
        pending[asm, model] = inst
    for (asm, model), inst in pending.items():
        others = [a for a,m in pending if m == model and a != asm] if cross else [asm]
        actions, limited = [], 0
        for other in others:
            certs, rejected = symmetries(st, inst, radius, pending[other,model] if cross else None)
            limited += rejected
            actions.extend(dict(cert,to=other) for cert in certs)
        encoded = zlib.compress(json.dumps(actions, separators=(",", ":")).encode(), 2) if actions else None
        results.append((eid, asm, model, len(inst), limited, len(actions), encoded))
    return results, len(raw)


def operators(args, pin):
    start = time.monotonic()
    c = readonly(args.database)
    cross = args.stage == "cross"
    path = args.out / (args.stage + ".building")
    d = begin_db(path, """create table symmetry(eid integer, assembly text, model integer,
        populated integer, assembly_only integer, certified integer, payload blob,
        primary key(eid,assembly,model)) without rowid;""")
    stats = Counter()
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for rows, nbytes in pool.map(inspect_one, source_rows(c, cross), chunksize=16):
            stats["originals"] += 1
            stats["read_bytes"] += nbytes
            stats["assemblies"] += len(rows)
            stats["with_actions"] += sum(int(r[5] > 0) for r in rows)
            stats["actions"] += sum(r[5] for r in rows)
            stats["assembly_only"] += sum(r[4] for r in rows)
            d.executemany("insert into symmetry values(?,?,?,?,?,?,?)", rows)
            if stats["originals"] % 4000 == 0:
                print(stats["originals"], stats["actions"], round(time.monotonic()-start,2), flush=True)
    if not cross:
        require(stats["originals"] == c.execute("select count(*) from experiment").fetchone()[0], "Original coverage")
    c.close()
    finish(d, path, dict(input_sha=pin, stats=stats, seconds=round(time.monotonic()-start,3),
                         limit_A=LIMIT, gemmi=gemmi.__version__, numpy=np.__version__))
