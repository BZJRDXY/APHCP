"""Native APHCP research records. No model-specific transformation or qualification."""
from functools import lru_cache
import gzip
import hashlib
import json
import sqlite3
import time

import gemmi
import numpy as np

from triplet_project import fingerprint, mapping_rows, read_json, select_records
from triplet_sources import checked, readonly, require
from triplet_motion import Layout, State, Model, Neighborhood, Window, compare, project
from triplet_motion import local_support, assess, placement, measured_target, encode
from triplet_chain_lookup import get_relation


SCHEMA = """
create table metadata(key text primary key, value text not null) without rowid;
create table asset(sha text primary key, bytes integer not null, atoms integer not null,
                   payload blob not null);
create table sample(trial integer primary key, sid text not null, pid integer not null,
 qualified_no integer not null, arm text not null, layer text not null, role text not null,
 chemistry text not null, holo text not null references asset(sha),
 apo text not null references asset(sha), ligand text not null references asset(sha),
 flags integer not null, motion text not null, scope text not null,
 unique(pid,qualified_no));
create index by_sid on sample(sid);
create index by_chemistry on sample(chemistry);
create table evidence(trial integer references sample(trial),kind text not null,
 payload blob not null, primary key(trial,kind));
create table performance(trial integer primary key references sample(trial),input_s real,
 export_s real,measure_s real,encode_s real,worker_s real,cpu_s real);
"""


def check_row(c, pairs, item):
    key=item["pid"],item["qualified_no"]
    r=c.execute("select * from candidates where pid=? and qualified_no=?",key).fetchone()
    require(r is not None and all(r[k]==item[k] for k in ("sid","layer","role","cid"))
            and (r["apo_pdb"],r["holo_pdb"],r["chemistry"])==(item["apo"],item["pdb"],item["chem"]),
            "Sample identity changed")
    pin=pairs.execute("select receipt_sha,copies,direct,evidence from pairs where sid=? and pdb=?",
                      (r["sid"],r["apo_pdb"])).fetchone()
    require(pin is not None and (pin[0],pin[2])==(r["receipt_sha"],0),"Eligibility changed")
    import zlib
    allowed,strict,deps=json.loads(zlib.decompress(pin[3]))
    require(not strict and pin[1]==len(allowed) and 0<=key[1]<len(allowed),"Copy outside eligibility")
    raw,_=read_json(r["receipt"],r["receipt_sha"])
    i=select_records(raw["records"],allowed)[key[1]]
    require(i==r["record_no"],"Wrong source observation")
    record=raw["records"][i]
    require((record["system_id"],record["candidate"],record["apo_observation"])==
            (r["sid"],r["apo_pdb"],json.loads(r["observation"]))
            and record["holo_identity"]==json.loads(r["holo_identity"])
            and fingerprint(record["holo_target_members"])==r["target_evidence_sha"]
            and mapping_rows(record)==json.loads(r["mapped_site"])
            and record["apo_original"]["sha256"]==r["apo_sha"]
            and record["apo_assembly"]["qc"]["sha256"]==r["apo_assembly_sha"]
            and [r["apo_path"],r["apo_sha"],r["apo_assembly_path"],r["apo_assembly_sha"]] in deps,
            "Mismatch in experimental observation")
    checked(r["system_cif"],r["system_sha"])
    checked(r["apo_assembly_path"],r["apo_assembly_sha"])
    source,_=read_json(r["source_mapping"],r["source_mapping_sha"])
    h=record["holo_identity"]
    require(source["artifact"]["sha256"]==r["system_sha"] and
            source["source_sha256"]==h["source_sha256"]==r["holo_sha"] and
            sorted(source["partner_member_identities"])==sorted(h["target_residue_instances"]) and
            sorted(source["binding_protein_instances"])==sorted(k[0] for k in h["binding_instances"]),
            "Stale source mapping")
    return dict(r),record,source


def chemical_record(path, target, mapping):
    """Keep source component definitions and explicit links. Never infer unobserved atoms."""
    block=gemmi.cif.read(path).sole_block()
    comps={member["identity"][6] for member in target["members"]}
    tables={}
    for tag in ("chem_comp","chem_comp_atom","chem_comp_bond"):
        data=block.get_mmcif_category("_"+tag+".")
        if data:
            field="id" if tag=="chem_comp" else "comp_id"
            tables[tag]=[dict(zip(data,cols)) for cols in zip(*data.values()) if cols[list(data).index(field)] in comps]
    defs={r["comp_id"] for r in tables.get("chem_comp_atom",[])}
    bonds={r["comp_id"] for r in tables.get("chem_comp_bond",[])}
    positions={int(s):int(j) for s,j in block.find(["_atom_site.id","_atom_site.label_seq_id"])
               if j.isdigit()}
    links=member_links(target,mapping["artifact"]["connections"],positions)
    return dict(components=tables,missing_atom_tables=sorted(comps-defs),member_links=links,
                without_bond_rows=sorted(comps-bonds),links=mapping["artifact"]["connections"],
                omitted=mapping["artifact"].get("omitted_touching_connections"),
                scope="deposited chemistry; explicit links in original atom numbering; no graph completion")


def member_links(target,connections,positions):
    """Evidence between observed members. Do not invent a bond order, fill gaps or fuse copies."""
    members=target["members"]
    lookup={}
    for i,(m,name,alt,el,serial,occ) in enumerate(target["atoms"]):
        lookup.setdefault(serial,[]).append((m,i))
    explicit=[]
    for connection in connections:
        src=connection["source"]
        if not (src["kind"].startswith("covale") or src["kind"]=="disulf"):
            continue
        pair=[lookup.get(int(e["id"]),[]) for e in src["ends"]]
        if len(pair)==2 and all(len(v)==1 for v in pair):
            (i,a),(j,b)=[v[0] for v in pair]
            if i!=j:
                explicit.append(dict(members=[i,j],atoms=[a,b],id=src["id"],kind=src["kind"],
                                     distance_A=float(np.linalg.norm(target["xyz"][a]-target["xyz"][b]))))
    by_chain={}
    for serial,entries in lookup.items():
        if serial not in positions:
            continue
        for m,i in entries:
            inst=members[m]["identity"][0]
            name=target["atoms"][i][1]
            if name in ("C","N"):
                by_chain.setdefault((inst,positions[serial],name),[]).append((m,i))
    adjacent=[]
    for (inst,n,name),left in by_chain.items():
        if name!="C":
            continue
        right=by_chain.get((inst,n+1,"N"),[])
        if len(left)==len(right)==1:
            (i,a),(j,b)=left[0],right[0]
            if target["atoms"][a][2] or target["atoms"][b][2]:
                continue
            d=float(np.linalg.norm(target["xyz"][a]-target["xyz"][b]))
            if 1.1<=d<=1.8:
                adjacent.append(dict(members=[i,j],atoms=[a,b],distance_A=d))
    reached={0}
    for _ in members:
        for row in explicit+adjacent:
            if reached.intersection(row["members"]):
                reached.update(row["members"])
    return dict(explicit=explicit,adjacent_CN=adjacent,unreached=sorted(set(range(len(members)))-reached))


def metal_neighbors(probe,points):
    """Each observed metal copy and every nearby target atom, including crystal images."""
    hits=[]
    for j,inst,i,d,crystal in probe.neighbors(points,5.):
        lab,pos,seq,name,entity,atom=probe.model.atom_table[i]
        if gemmi.Element(atom.element).is_metal:
            hits.append([j,inst,lab,seq,name,atom.name,atom.element,atom.serial,
                         atom.alt,atom.occupancy,d,crystal])
    return sorted(hits)


def compact_structure(model,assembly,copies,role,target=None,*,gzip_level=3):
    """Emit a selected assembly in native axes. Each copy keeps its own label and atom crosswalk."""
    require(role in ("apo","holo","ligand") and (role=="ligand")==bool(target),"Bad component")
    require(len(set(copies))==len(copies) and copies,"Invalid chain set")
    doc=gemmi.cif.Document()
    block=doc.add_new_block(model.pdb+"_"+role)
    block.set_pair("_entry.id",gemmi.cif.quote(model.pdb))
    for k,value in (("role",role),("assembly",assembly),("model",model.model),("source_sha256",model.pin)):
        block.set_pair("_aphcp_source."+k,gemmi.cif.quote(str(value)))
    names=("group_PDB id type_symbol label_atom_id label_alt_id label_comp_id label_asym_id "
           "label_entity_id label_seq_id pdbx_PDB_ins_code Cartn_x Cartn_y Cartn_z occupancy "
           "B_iso_or_equiv pdbx_formal_charge auth_seq_id auth_comp_id auth_asym_id auth_atom_id pdbx_PDB_model_num").split()
    block.init_loop("_atom_site.",names)
    rows={}
    selected={model.assembly(assembly)[inst][0] for inst in copies}
    seen=set()
    for m in model.st:
        if m.num!=model.model:
            continue
        for chain in m:
            for res in chain:
                for a in res:
                    if a.element.is_hydrogen or not a.occ>0:
                        continue
                    require(a.serial not in seen,"Non-unique source atom ID")
                    seen.add(a.serial)
                    if res.subchain not in selected:
                        continue
                    rows[a.serial]=(chain.name,res.entity_id,res.seqid.num,res.seqid.icode.strip(),
                                    a.b_iso,a.charge,res.het_flag)
    del seen
    allowed={}
    if target:
        for j,name,alt,el,serial,occ in target["atoms"]:
            member=target["members"][j]["identity"]
            require((member[0],serial) not in allowed,"Repeated target atom")
            allowed[member[0],serial]=j
    # Keep the crosswalk in the CIF loop, not a second assembly-sized Python list.
    cross=block.init_loop("_aphcp_atom.",["id","source_id","source_label","source_author","operator","member"])
    atoms=block.find_loop("_atom_site.id").get_loop()
    total=0
    quote=gemmi.cif.quote
    for inst in sorted(copies):
        lab,op,t=model.assembly(assembly)[inst]
        count=total
        for ix in model.indices[lab]:
            label,pos,seq,comp,entity,a=model.atom_table[ix]
            key=(inst,a.serial)
            if target and key not in allowed:
                continue
            author,eid,num,ins,b,charge,het=rows[a.serial]
            x,y,z=t.apply(a.xyz)
            require(np.isfinite([x,y,z]).all() and label==lab,"Invalid transformed position")
            total+=1
            ordinal=str(total)
            qname=quote(a.name)
            atoms.add_row(["HETATM" if het=="H" else "ATOM",ordinal,a.element,qname,a.alt or ".",
                           quote(comp),quote(inst),quote(eid) if eid else "?",str(pos) if pos is not None else ".",
                           quote(ins) if ins else "?",f"{x:.8f}",f"{y:.8f}",f"{z:.8f}",f"{a.occupancy:.9g}",
                           f"{b:.8g}" if np.isfinite(b) else "?",str(charge) if charge else "?",
                           str(num),quote(comp),quote(inst),qname,str(model.model)])
            cross.add_row([ordinal,str(a.serial),quote(label),quote(author),quote(op),
                           str(allowed.pop(key)) if target else "."])
        require(total>count,"Empty assembly instance")
    require(not allowed,"Missing target atom")
    raw=doc.as_string().encode()
    return hashlib.sha256(raw).hexdigest(),len(raw),total,gzip.compress(raw,compresslevel=gzip_level,mtime=0)


@lru_cache(1)
def sources(base,reg,pair_index):
    c=readonly(base)
    c.row_factory=sqlite3.Row
    return c,readonly(reg/"chains.sqlite"),readonly(reg/"mapping.sqlite"),readonly(pair_index)


def motion(holo_model,apo_model,rel,target,identity,assembly):
    layout=Layout(rel)
    x=State(layout,holo_model,rel,holo=True)
    y=State(layout,apo_model,rel)
    probe=Neighborhood(apo_model,assembly,y.instances.values())
    omit={(target["members"][i[0]]["identity"][0],i[4]) for i in target["atoms"]}
    original=Neighborhood(holo_model,identity["assembly"],x.instances.values(),omit)
    ha,frames=compare(layout,x,y,x.valid&y.valid)
    ha["projection"]=project(probe,target,frames)
    ha["support"]=local_support(layout,x,y,target["xyz"],frames["core"][0])
    ha["space"]=Window(target["xyz"],original).measure(probe,frames["core"][0])
    ha["assignment"]=y.instances
    metals={"holo":metal_neighbors(original,target["xyz"])}
    for name in ("core","pocket"):
        frame=frames[name][0]
        metals[name]=None if frame is None else metal_neighbors(probe,frame.apply(target["xyz"]))
    p=placement(layout,x,y,target,apo_model,assembly)
    guard=assess(layout,x,y,ha,measured_target(x,target),p)
    return dict(layout=layout.record(),holo_state=x.record(),apo_state=y.record(),HA=ha,placement=p,
                guard_HA=guard,holo_environment=original.probe(target["xyz"],target["atoms"]),
                metals=metals)


class BatchCache:
    """Per worker group. Only reuse coordinates with exact source and instance pins."""
    def __init__(self,*,gzip_level=3):
        require(type(gzip_level) is int and gzip_level in (3,6),"Invalid structure compression level")
        self.gzip_level=gzip_level
        self.stats={"parsed":0,"model_hits":0,"exported":0,"asset_hits":0}
        self.models={}
        self.assets={}

    def model(self,r,side,num):
        path,pin,pdb=(r[side+"_"+k] for k in ("path","sha","pdb"))
        key=path,pin,pdb,num
        if key in self.models:
            self.stats["model_hits"]+=1
            self.models[key]=self.models.pop(key)
            return self.models[key]
        self.stats["parsed"]+=1
        obj=Model(*key)
        if len(self.models)>=2:
            self.models.pop(next(iter(self.models)))
        self.models[key]=obj
        return obj

    def component(self,model,assembly,copies,role,target=None):
        identity=None if target is None else fingerprint([target["members"],target["atoms"]])
        key=model.pin,model.pdb,model.model,assembly,tuple(sorted(copies)),role,identity
        if key not in self.assets:
            self.assets[key]=compact_structure(model,assembly,copies,role,target,gzip_level=self.gzip_level)
            self.stats["exported"]+=1
        else:
            self.stats["asset_hits"]+=1
        return self.assets[key]


def create_record(job,cache=None):
    item,base,reg,pair_index=job
    t=time.monotonic()
    cpu=time.process_time()
    c,ch,m,pairs=sources(base,reg,pair_index)
    r,ev,mapping=check_row(c,pairs,item)
    rel=get_relation(c,ch,m,r["pid"],r["qualified_no"])
    require(rel["flags"]==item["flags"] and rel["sid"]==item["sid"],"Chain audit changed")
    ident=ev["holo_identity"]
    if cache is None:
        cache=BatchCache()
    h=cache.model(r,"holo",ident["model_scope"][0])
    a=cache.model(r,"apo",r["apo_model"])
    target=h.target(ident,ev["holo_target_members"])
    for link in rel["pairs"]:
        h.receptor(link["holo"])
        a.receptor(link["apo"])
    hset=[p["holo"]["instance"] for p in rel["pairs"]]
    aset=[p["apo"]["instance"] for p in rel["pairs"]]
    require(set(hset)=={v[0] for v in ident["binding_instances"]} and set(aset)==set(json.loads(r["apo_chains"])),
            "Unexpected receptor set")
    t1=time.monotonic()
    pieces=[cache.component(h,ident["assembly"],hset,"holo"),
            cache.component(a,r["apo_assembly"],aset,"apo"),
            cache.component(h,ident["assembly"],list({k[0] for k in ident["target_residue_instances"]}),"ligand",target)]
    evidence=dict(source=r,register=rel,target=target,chemistry=chemical_record(r["holo_path"],target,mapping),
                  original_members=ev["holo_target_members"],scope=dict(
                      eligibility="STAGED_STRUCTURAL_ONLY",direction="Holo_to_Apo",distances="angstrom",
                      angles="degree",atoms="positive occupancy deposited heavy atoms",full_register=not bool(rel["flags"]&255)))
    t2=time.monotonic()
    if rel["flags"]&255:
        evidence["restriction"]=dict(reason="register_limited",flags=rel["flags"],findings=rel["findings"])
    else:
        evidence.update(motion(h,a,rel,target,ident,r["apo_assembly"]))
    t3=time.monotonic()
    packed={key:encode(value) for key,value in evidence.items()}
    end=time.monotonic()
    return item,pieces,packed,(t1-t,t2-t1,t3-t2,end-t3,end-t,time.process_time()-cpu)


def insert(db,result):
    item,pieces,packed,times=result
    trial=item["trial"]
    for row in pieces:
        db.execute("insert into asset values(?,?,?,?) on conflict(sha) do nothing",row)
    db.execute("insert into sample values(?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
               (trial,*(item[k] for k in ("sid","pid","qualified_no","arm","layer","role","chem")),
                *(p[0] for p in pieces),item["flags"],"measured" if "HA" in packed else "limited",
                "STAGED_STRUCTURAL_ONLY"))
    db.executemany("insert into evidence values(?,?,?)",((trial,k,b) for k,b in packed.items()))
    db.execute("insert into performance values(?,?,?,?,?,?,?)",(trial,*times))
