"""Aggregate scope and limitations of a sealed full-chain audit, without averaging copies into sites."""
import argparse
from collections import Counter
from functools import lru_cache
import json
from pathlib import Path
import time
import zlib

from triplet_chain_map import create, finish
from triplet_chain_lookup import open_register
from triplet_register import Context
from triplet_sources import dump, require


def author_agreement(holo,apo):
    """Compare deposited positions, not UniProt offsets. Missing residues are not agreements."""
    shared=holo.keys() & apo.keys()
    n=sum(holo[i]!=apo[i] for i in shared)
    return len(shared),n


def classify_conflicts(c,ch,db,folder,pin):
    # A diagnostic subdivision only. Never rewrite or clear the original flag.
    ctx=Context(c,ch,False)
    @lru_cache(maxsize=100000)
    def numbers(key):
        raw=ch.execute("select residues from chain where id=?",(key,)).fetchone()[0]
        return {i:auth for i,auth,comp,mask in json.loads(zlib.decompress(raw)) if mask&2}

    @lru_cache(maxsize=100000)
    def check(left,right):
        mode,visible=db.execute("""select method,common_ca from bridge
            join register on register.id=reg where h=? and a=?""",(left,right)).fetchone()
        if mode!="identical":
            return 0
        n,changes=author_agreement(numbers(left),numbers(right))
        require(n==visible,"Disagreement in visible position counts")
        return 2 if n and not changes else 1
    path=folder/"numbering.building"
    out=create(path,"""create table conflicts(pid integer,qualified_no integer,tier integer not null,
            primary key(pid,qualified_no)) without rowid;""")
    sql="""select p.pid,p.hid,p.exp_id,r.cid,r.aid,r.qualified_no from m.relation_map m
        join relation r using(pid,qualified_no) join pair p using(pid) where m.flags&2
        order by r.pid,r.qualified_no"""
    counts=Counter()
    for pid,hid,ae,cid,aid,q in c.execute(sql):
        tier=min(check(x,y) for _,_,x,y in ctx.links(hid,ae,cid,aid))
        out.execute("insert into conflicts values(?,?,?)",(pid,q,tier))
        counts[tier]+=1
    require(sum(counts.values())==db.execute("select count(*) from relation_map where flags&2").fetchone()[0],
            "Incomplete conflict register")
    meta=dict(verified_sha=pin,tiers=dict(counts))
    finish(out,path,meta)
    return meta


def stats(c):
    groups={}
    clause = """ from m.relation_map r join pair p using(pid) join holo h using(hid)
        left join geo.pair_geometry g on g.pid=r.pid and g.qualified_no=r.qualified_no """
    # The geometry worklist can be used to schedule measurements. Never transfer
    # its base sample's evidence to the other members.
    summary = """select h.layer, count(*),sum((flags&28)=0),sum((flags&60)=0),
      sum((flags&255)=0),sum((flags&511)=0),sum((flags&511)=0 and 5*same_ca>=4*a_observed
      and 5*same_ca>=4*h_observed and same_ca>=20),
      sum((flags&255)=0 and same_ca>=20 and 5*same_ca>=4*a_observed and 5*same_ca>=4*h_observed),
      sum((flags&255)=0 and (flags&1024)!=0),sum((flags&255)=0 and (flags&2048)!=0)
    """
    fields=("rows","local_numbers","local_ca","clear_mapping","strict_subset","strict_coverage_probe",
            "coverage_probe","clear_incomplete_backbone","clear_alternates")
    for key,where in [("all",""),("base","where g.pid is null")]:
        result={}
        for layer,*ns in c.execute(summary + clause + where+" group by h.layer"):
            result[layer]=dict(zip(fields,ns))
        groups[key]=dict(total={k:sum(d[k] for d in result.values()) for k in fields},by_layer=result)
    conditions={"clear":"(flags&255)=0", "strict":"(flags&511)=0",
                "local_ca":"(flags&60)=0","local_numbers":"(flags&28)=0",
                "coverage_probe":"(flags&255)=0 and same_ca>=20 and 5*same_ca>=4*a_observed and 5*same_ca>=4*h_observed"}
    parts = ",".join("sum("+v+")" for v in conditions.values())
    sites={key:Counter() for key in conditions}
    layers={}
    for hid,layer,total,*ok in c.execute("select h.hid,h.layer,count(*),"+parts+clause+"group by p.hid"):
        for name,n in zip(conditions,ok):
            category="all" if n==total else ("some" if n else "none")
            sites[name][category]+=1
            if name=="clear":
                layers.setdefault(layer,Counter())[category]+=1
    groups["sites"]=sites
    groups["sites_by_layer"]=layers
    extra={}
    for bits in (1,2,4,8,16,32,64,128,256,512,1024,2048,4096):
        values=c.execute("""select count(*),count(distinct pid),count(distinct hid)
            from m.relation_map join pair using(pid) where flags&?""",(bits,)).fetchone()
        extra[str(bits)]=dict(zip(("copies","pairs","sites"),values))
    groups["limitations"]=extra
    groups["direct_comparison"]=dict(zip(("reused","mismatched"),c.execute("""
        select count(*),sum(a.common_ca!=b.common_ca or a.same_ca!=b.same_ca or a.backbone!=b.backbone
        or a.flags!=b.flags or a.site_n!=b.site_n or a.h_observed!=b.h_observed or a.a_observed!=b.a_observed)
        from geo.pair_geometry g join m.relation_map a on g.pid=a.pid and g.base_no=a.qualified_no
        join m.relation_map b on g.pid=b.pid and g.qualified_no=b.qualified_no""").fetchone()))
    groups["pairs"]=dict(zip(("pairs","with_clear","all_clear","with_strict","all_strict"),c.execute("""
        select count(*),sum(ok>0),sum(ok=n),sum(nstrict>0),sum(nstrict=n) from
        (select pid,count(*) n,sum((flags&255)=0) ok,sum((flags&511)=0) nstrict from m.relation_map group by pid)
        """).fetchone()))
    groups["breakdown"]=dict(c.execute("""select state,count(*) from
        (select case when flags&28 then 'site_unresolved' when flags&32 then 'site_ca_missing'
        when flags&64 then 'mixed_monomer' when flags&2 then 'reference_conflict'
        when flags&1 then 'unresolved_tie' when flags&128 then 'no_common_ca'
        when flags&256 then 'aligned_with_differences' else 'strict_subset' end state from m.relation_map)
        group by state"""))
    require(sum(groups["breakdown"].values())==groups["all"]["total"]["rows"],"Status totals")
    return groups


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("source","geometry","folder","output"):
        p.add_argument("--"+key,type=Path,required=True)
    p.add_argument("--pin",required=True)
    p.add_argument("--numbering",action="store_true")
    args=p.parse_args()
    start=time.monotonic()
    require(not args.output.exists(),"Choose a new summary")
    c,ch,db=open_register(args.source,args.geometry,args.folder,args.pin)
    for name,path in (("m",args.folder/"mapping.sqlite"),("geo",args.geometry/"groups.sqlite")):
        c.execute("attach database ? as "+name,(path.absolute().as_uri()+"?mode=ro&immutable=1",))
    c.execute("pragma temp_store=memory")
    data=stats(c)
    if args.numbering:
        data["numbering"]=classify_conflicts(c,ch,db,args.folder,args.pin)
    data.update(receipt_sha=args.pin,seconds=round(time.monotonic()-start,3))
    for d in (c,ch,db):
        d.close()
    dump(args.output,data)
    print(json.dumps(data))
