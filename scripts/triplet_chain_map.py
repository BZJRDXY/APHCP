"""Index deposited receptor sequences, exact original numbering and modeled positions."""
import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import gzip
import hashlib
import json
import os
from pathlib import Path
import sqlite3
import time
import zlib

import gemmi

from triplet_sources import checked, digest, dump, readonly, require
from triplet_project import compact
from triplet_redundancy import open_verified


def finish(conn, path, meta):
    conn.commit()
    require(conn.execute("pragma integrity_check").fetchall()==[("ok",)], "Database integrity")
    conn.close()
    out = path.with_suffix(".sqlite")
    os.link(path, out)
    path.unlink()
    meta["sha256"], meta["bytes"] = digest(out)
    dump(out.with_suffix(".json"),meta)
    print(compact(meta),flush=True)


def create(path, schema):
    require(not path.exists() and not path.with_suffix(".sqlite").exists(), "New destination required")
    db = sqlite3.connect(path)
    db.executescript("pragma journal_mode=off; pragma temp_store=memory; pragma cache_size=-393216;" + schema)
    return db


def source_rows(c, eids=None):
    needed = defaultdict(lambda:defaultdict(set))
    for e, a, m, names in c.execute("select exp_id,assembly,model,chains from chain_set"):
        if eids is None or e in eids:
            needed[e][a,m].update(json.loads(names))
    for e, ident in c.execute("select exp_id,identity_json from holo"):
        if eids is not None and e not in eids:
            continue
        i = json.loads(ident)
        require(len(i["model_scope"])==1, "Holo model ambiguity")
        needed[e][i["assembly"],i["model_scope"][0]].update(x[0] for x in i["binding_instances"])
    for e,pdb,sha,path in c.execute("""select e.eid,e.pdb,e.sha,a.path from experiment e join
            (select exp_id,min(fid) fid from (select exp_id,source_id fid from pair union all
             select exp_id,source_id fid from holo) group by exp_id) u on e.eid=u.exp_id
            join asset a on a.fid=u.fid order by a.path"""):
        if e in needed:
            yield e,pdb,sha,path,dict(needed.pop(e))
    require(not needed, "Incomplete source selection")


def reference_ranges(block):
    refs = block.get_mmcif_category("_struct_ref.")
    align = block.get_mmcif_category("_struct_ref_seq.")
    lookup = {}
    for i,r in enumerate(refs.get("id",[])):
        if refs["db_name"][i] != "UNP":
            continue
        iso = refs.get("pdbx_db_isoform",())
        lookup[r] = (refs["entity_id"][i],iso[i] if iso else None)
    out = defaultdict(list)
    for i,r in enumerate(align.get("ref_id",[])):
        if r not in lookup:
            continue
        entity,iso = lookup[r]
        acc = align["pdbx_db_accession"][i]
        if not acc or (iso and iso!=acc):
            continue
        vals = [align[k][i] for k in ("seq_align_beg","seq_align_end","db_align_beg","db_align_end")]
        if any(not v or not v.isdigit() for v in vals):
            continue
        l,h,u,v = map(int,vals)
        if h-l != v-u or not 0 < l <= h or not 0 < u <= v:
            continue
        for name in str(align["pdbx_strand_id"][i]).split(","):
            out[entity,name.strip()].append((acc,l,h,u,v))
    return out


def residue_state(r):
    # Keep missing deposited residues separate from zero occupancy and from missing CA.
    backbone = set()
    alt = set()
    seen = False
    for atom in r:
        if atom.occ > 0:
            seen = True
            if atom.name in ("N","CA","C","O"):
                backbone.add(atom.name)
            if atom.altloc not in ("\0"," ",""):
                alt.add(atom.altloc)
    mask = int(seen) | (2 if "CA" in backbone else 0) | (4 if len(backbone)==4 else 0) | (8 if alt else 0)
    return [str(r.seqid),r.name,mask]


def read_original(job):
    e,pdb,pin,path,requests = job
    raw = Path(path).read_bytes()
    require(hashlib.sha256(raw).digest()==pin, "Original changed " + pdb)
    data = gzip.decompress(raw) if raw.startswith(b"\x1f\x8b") else raw
    block = gemmi.cif.read_string(data).sole_block()
    st = gemmi.make_structure_from_block(block)
    require(st.name.upper()==pdb, "Wrong PDB " + pdb)
    models = {m.num:m for m in st}
    assemblies = {a.name:a for a in st.assemblies}
    registers = reference_ranges(block)
    wanted, instances = defaultdict(set), []
    for (a,m),keys in requests.items():
        count = Counter()
        require(m in models and a in assemblies,"Unknown model/assembly " + pdb)
        hit = set()
        for gen in assemblies[a].generators:
            for op in gen.operators:
                for label in gen.subchains:
                    count[label] += 1
                    key = f"{count[label]}.{label}"
                    if key in keys:
                        wanted[m].add(label)
                        instances.append((e,a,m,key,label,op.name))
                        hit.add(key)
        require(hit==keys, "Unresolved assembly instance " + pdb)
    chains = []
    for m,labels in wanted.items():
        table = defaultdict(list)
        for ch in models[m]:
            for r in ch:
                if r.subchain in labels:
                    table[r.subchain].append((ch.name,r))
        for label in sorted(labels):
            chain = table[label]
            ids = {(author,r.entity_id) for author,r in chain}
            require(len(ids)==1, f"Nonunique chain {pdb} {label}")
            author, entity = ids.pop()
            seq = st.get_entity(entity).full_sequence
            require(bool(seq), f"No deposited sequence {pdb} {label}")
            # Unmodeled positions are present in seq and absent in the sparse coordinate table.
            entries = defaultdict(list)
            for _,r in chain:
                require(r.label_seq and 1<=r.label_seq<=len(seq),f"Sequence bounds {pdb} {label}")
                entries[r.label_seq].append(residue_state(r))
            observed = [[k,*vs[0]] if len(vs)==1 else [k,None,None,16] for k,vs in sorted(entries.items())]
            encoded = zlib.compress(compact(observed).encode(),2)
            chains.append((e,m,label,author,entity,compact(seq),compact(registers[entity,author]),encoded))
    return e,chains,instances,len(raw)


def extract(c,args,pin):
    start = time.monotonic()
    path = args.out / "chains.building"
    db = create(path, """
        create table sequence(id integer primary key, monomers text not null);
        create table chain(id integer primary key, eid integer,model integer,label text, author text, entity text,
            seq integer, refs text, residues blob,unique(eid,model,label));
        create table instance(eid integer,assembly text,model integer,instance text,label text,operator text,
            primary key(eid,assembly,model,instance)) without rowid;""")
    stats, seqs = Counter(),{}
    eids = None
    if args.pilot:
        eids = {r[0] for r in c.execute("""select exp_id from pair where hid in (1,2,23,1421)
            union select exp_id from holo where hid in (1,2,23,1421)""")}
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for eid, chains, instances, size in pool.map(read_original,source_rows(c,eids),chunksize=12):
            for e,m,label,author,entity,s,refs,obs in chains:
                sid = seqs.setdefault(s,len(seqs)+1)
                db.execute("insert into chain values(null,?,?,?,?,?,?,?,?)",(e,m,label,author,entity,sid,refs,obs))
            db.executemany("insert into instance values(?,?,?,?,?,?)",instances)
            stats.update(originals=1, chains=len(chains), instances=len(instances), source_bytes=size)
            if stats["originals"]%5000==0:
                print("sources",stats["originals"],round(time.monotonic()-start,2),flush=True)
    db.executemany("insert into sequence values(?,?)",((idx,s) for s,idx in seqs.items()))
    stats["sequences"]=len(seqs)
    require(stats["originals"]==(len(eids) if eids else c.execute("select count(*) from experiment").fetchone()[0]),
            "Source counts")
    finish(db,path,dict(stats=stats,input_sha=pin,pilot=args.pilot,gemmi=gemmi.__version__,
                        seconds=round(time.monotonic()-start,3)))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("source","geometry","out","scratch"):
        p.add_argument("--"+name,type=Path,required=True)
    p.add_argument("--seal",required=True)
    p.add_argument("--workers",type=int,default=8)
    p.add_argument("--pilot",action="store_true")
    p.add_argument("stage",choices=("extract","map","verify"))
    args=p.parse_args()
    require(args.workers>0,"No workers")
    c,g=open_verified(args.source,args.geometry,args.seal)
    pin=json.loads((args.geometry/"verified.json").read_bytes())["input_sha"]
    if args.pilot:
        args.out=args.out/"pilot"
        args.scratch=args.scratch/"pilot"
    args.out.mkdir(exist_ok=True,parents=True)
    args.scratch.mkdir(exist_ok=True,parents=True)
    print("start",time.time(),args.stage,args.pilot,flush=True)
    if args.stage=="extract":
        extract(c,args,pin)
    elif args.stage=="map":
        from triplet_register import build
        build(c,args,pin)
    else:
        from verify_triplet_register import verify
        verify(c,args,pin)
    c.close()
    g.close()


if __name__=="__main__":
    main()
