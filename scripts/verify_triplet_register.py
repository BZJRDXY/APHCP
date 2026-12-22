"""Audit every qualified observation and independently replay sampled mmCIF atom rows."""
from collections import Counter,defaultdict
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import gzip
import hashlib
import json
import time
import zlib

import gemmi

from triplet_sources import checked, digest, dump, readonly, require
from triplet_project import compact
from triplet_register import FLAGS, PILOT, chain_db, mapped, anchors
from triplet_chain_lookup import get_relation, positions


def source_control(c,ch,db,pid,q):
    """Read CIF columns directly, independently of the Structure residue iterator."""
    obj=get_relation(c,ch,db,pid,q)
    stats=Counter()
    for row in obj["pairs"]:
        for role in ("holo","apo"):
            rec=row[role]
            key="h" if role=="holo" else "p"
            sql=f"""select e.sha,a.path from pair p join holo h using(hid)
                join experiment e on e.eid={key}.exp_id join asset a on a.fid={key}.source_id
                where p.pid=? and e.eid=?"""
            pin,fn=c.execute(sql,(pid,rec["eid"])).fetchone()
            blob=open_bytes(fn)
            require(hashlib.sha256(blob).digest()==pin, "Original changed")
            if blob[:2]==b"\x1f\x8b":
                blob=gzip.decompress(blob)
            b=gemmi.cif.read_string(blob).sole_block()
            full=defaultdict(list)
            for e,i,name in b.find("_entity_poly_seq.",["entity_id","num","mon_id"]):
                if e==rec["entity"]:
                    full[int(i)].append(gemmi.cif.as_string(name))
            require([",".join(full[n]) for n in sorted(full)]==rec["deposited"],"Deposited monomers")
            found=defaultdict(set)
            ca=set()
            for label,model,idx,auth,num,ins,name,atom,occ in b.find("_atom_site.",[
                    "label_asym_id","pdbx_PDB_model_num","label_seq_id","auth_asym_id","auth_seq_id",
                    "pdbx_PDB_ins_code","label_comp_id","label_atom_id","occupancy"]):
                if gemmi.cif.as_string(label)!=rec["label"] or int(model)!=rec["model"]:
                    continue
                require(gemmi.cif.as_string(auth)==rec["author_chain"],"Chain identity")
                found[int(idx)].add((str(int(num)) + gemmi.cif.as_string(ins),gemmi.cif.as_string(name)))
                if gemmi.cif.as_string(atom)=="CA" and float(occ)>0:
                    ca.add(int(idx))
            require(found.keys()==rec["observations"].keys(),"Observation coverage")
            for n,(auth,name,state) in rec["observations"].items():
                if state&16:
                    continue
                require(found[n]=={(auth,name)} and (n in ca)==bool(state&2),"Coordinate witness")
            stats["source_chain_readbacks"]+=1
            stats["observed_positions"]+=len(found)
        pairs=list(positions(row["holo"],row["apo"],row["segments"]))
        require(sum(v[-2] for v in pairs)==row["common_ca"] and
                sum(v[-1] for v in pairs)==row["same_ca"],"CA readback")
    return stats


def open_bytes(path):
    with open(path,"rb") as stream:
        return stream.read()


def init_worker(source,folder):
    global SRC,CHAINS,MAP
    SRC=readonly(source)
    CHAINS=readonly(folder/"chains.sqlite")
    MAP=readonly(folder/"mapping.sqlite")
    for f in (chain,side,register,pocket,assignment,bridge,entry):
        f.cache_clear()


@lru_cache(maxsize=1500)
def chain(k):
    blob,seq=CHAINS.execute("select residues,seq from chain where id=?",(k,)).fetchone()
    records={i:(num,comp,m) for i,num,comp,m in json.loads(zlib.decompress(blob))}
    return records,seq,sum(bool(v[2]&1) for v in records.values())


@lru_cache(maxsize=32000)
def side(e,asm,model,instance):
    k,label=CHAINS.execute("""select id,instance.label from instance join chain using(eid,model,label)
        where eid=? and assembly=? and model=? and instance=?""",(e,asm,model,instance)).fetchone()
    require(label==instance.split(".",1)[1],"Instance label")
    return k


@lru_cache(maxsize=6000)
def register(rid):
    x,y,method,conflicts,spans=MAP.execute("""select hseq,aseq,method,conflicts,segments
        from register where id=?""",(rid,)).fetchone()
    return x,y,method,conflicts,mapped(json.loads(spans))


@lru_cache(maxsize=20000)
def pocket(mid):
    return json.loads(SRC.execute("select residues from residue_map where mid=?",(mid,)).fetchone()[0])


@lru_cache(maxsize=5000)
def assignment(aid):
    return json.loads(SRC.execute("select correspondence from assignment where aid=?",(aid,)).fetchone()[0])


@lru_cache(maxsize=20000)
def bridge(x,y):
    return MAP.execute("select reg,common_ca,common_same_ca,common_backbone from bridge where h=? and a=?",
                       (x,y)).fetchone()


@lru_cache(maxsize=2500)
def entry(hid):
    e,i=SRC.execute("select exp_id,identity_json from holo where hid=?",(hid,)).fetchone()
    j=json.loads(i)
    return e,j["assembly"],j["model_scope"][0],{r[0] for r in j["binding_instances"]}


def part(bounds):
    low,high=bounds
    summary=Counter()
    source=SRC.execute("""select r.pid,r.qualified_no,p.hid,p.exp_id,t.assembly,t.model,t.chains,r.aid,r.mid
        from relation r join pair p using(pid) join chain_set t using(cid)
        where r.pid between ? and ? order by r.pid,r.qualified_no""",bounds)
    measured=MAP.execute("select * from relation_map where pid between ? and ? order by pid,qualified_no",bounds)
    findings=dict(((p,q),json.loads(j)) for p,q,j in MAP.execute("select * from findings where pid between ? and ?",bounds))
    for pid,q,hid,ae,asm,model,chains,aid,mid in source:
        key=(pid,q)
        obs=next(measured)
        require(obs[:2]==key,"Key mismatch")
        he,hass,hm,expected=entry(hid)
        assignments=assignment(aid)
        require({v[0] for v in assignments}==expected and sorted(v[1] for v in assignments)==json.loads(chains)
                and len(assignments)==len(expected),"Chain coverage")
        by_side={}
        ca=same=bb=hn=an=status=0
        for h,a in assignments:
            x=side(he,hass,hm,h)
            y=side(ae,asm,model,a)
            rid,n,u,v=bridge(x,y)
            hi,ai,mode,conflict,mp=register(rid)
            left,hs,ho=chain(x)
            right,as_,ao=chain(y)
            require((hs,as_)==(hi,ai),"Chain/sequence register")
            by_side[h,a]=(left,right,mp)
            ca+=n
            same+=u
            bb+=v
            hn+=ho
            an+=ao
            if conflict:
                status|=2
            if mode in ("tied","tie_limit","size_pending"):
                status|=1
            if n==0:
                status|=128
        rows=pocket(mid)
        require(obs[3:]==(ca,same,bb,hn,an,len(rows)) and 0<=same<=ca<=min(hn,an) and 0<=bb<=ca,
                "Relation totals")
        issues=[]
        checked_sides=set()
        for k,(h,i,hu,hc,a,j,au,ac) in enumerate(rows):
            if (h,a)==(None,None):
                require(len(assignments)==1,"Missing chain labels")
                h,a=assignments[0]
            checked_sides.add((h,a))
            left,right,mp=by_side[h,a]
            one,two=left.get(i),right.get(j)
            bits=0 if mp.get(i)==j else (4 if i in mp else 8)
            if not one or not two or (one[0],one[1],two[0],two[1])!=(str(hu),hc,str(au),ac):
                bits|=16
            if one and two:
                if not (one[2]&2 and two[2]&2):
                    bits|=32
                if not (one[2]&4 and two[2]&4):
                    bits|=1024
                if one[2]&8 or two[2]&8:
                    bits|=2048
                if one[1]!=two[1]:
                    bits|=4096
            if bits&60:
                issues.append([k,bits])
            status|=bits
        require(status==(obs[2] & (1|2|4|8|16|32|128|1024|2048|4096)) and
                issues==findings.pop(key,[]) and checked_sides==by_side.keys(),"Pocket verification")
        summary["copies"]+=1
        summary["chains"]+=len(assignments)
        summary["site_residues"]+=len(rows)
        summary["issue_rows"]+=len(issues)
    require(next(measured,None) is None and not findings,"Unbound result")
    return summary


def check_registers(ch,db):
    seq={i:json.loads(v) for i,v in ch.execute("select * from sequence")}
    stats=Counter()
    for rid,x,y,method,nopt,n,s,anchors_n,conflict,j in db.execute("select * from register"):
        left,right=seq[x],seq[y]
        h=a=size=total=0
        for i,k,num in json.loads(j):
            require(i>h and k>a and num>0,"Non-monotonic register")
            h,a=i+num-1,k+num-1
            require(h<=len(left) and a<=len(right),"Out of range register")
            total+=sum(one==two and one not in ("UNK","X","?") for one,two in zip(left[i-1:h],right[k-1:a]))
            size+=num
        require(size==n and s==total and conflict<=anchors_n,"Register counts")
        stats[method]+=1
    return dict(stats)


def verify(c,args,pin):
    start=time.monotonic()
    ch=chain_db(args,pin)
    build=json.loads((args.out/"mapping.json").read_bytes())
    require(build["input_sha"]==pin and build["pilot"]==args.pilot,"Build mismatch")
    checked(args.out/"chains.sqlite",build["chains_pin"])
    checked(args.out/"mapping.sqlite",build["sha256"])
    db=readonly(args.out/"mapping.sqlite")
    registrations=check_registers(ch,db)
    require(sum(registrations.values())==build["stats"]["registers"],"Register coverage")
    if args.pilot:
        bounds=[(pid,pid) for pid, in c.execute("select pid from pair where hid in (1,2,23,1421)")]
    else:
        low,high=c.execute("select min(pid),max(pid) from pair").fetchone()
        bounds=[(p,min(p+3999,high)) for p in range(low,high+1,4000)]
    stats=Counter()
    with ProcessPoolExecutor(max_workers=args.workers,initializer=init_worker,initargs=(args.source,args.out)) as pool:
        results=pool.map(part,bounds)
        for conn in (ch,db):
            require(conn.execute("pragma integrity_check").fetchall()==[("ok",)],"SQLite integrity")
        for i,out in enumerate(results):
            stats.update(out)
            if i%40==0:
                print("verified",i,stats["copies"],round(time.monotonic()-start,2),flush=True)
    require(all(stats[k]==build["stats"][k] for k in ("copies","chains","site_residues")),"Coverage")
    by_layer={}
    probes={}
    for layer in ("ordinary","complex_small_molecule","complex_glycan","complex_peptide"):
        q="""select p.pid from pair p join holo h using(hid) where layer=?"""
        if args.pilot:
            q+=" and h.hid in (1,2,23,1421)"
        rows=c.execute(q+" order by p.pid",(layer,)).fetchall()
        n=1 if args.pilot else 8
        sample=[rows[j*len(rows)//n][0] for j in range(n)]
        for pid in sample:
            probes[pid,0]=layer
    if not args.pilot:
        for pid in (26072,26073,419930,136611):
            for q, in c.execute("select qualified_no from relation where pid=? order by qualified_no desc limit 2",(pid,)):
                probes[pid,q]="control"
    control=Counter()
    for pid,q in probes:
        control.update(source_control(c,ch,db,pid,q))
    print("source witnesses",len(probes),control,flush=True)
    c.execute("attach database ? as m",((args.out/"mapping.sqlite").absolute().as_uri()+"?mode=ro&immutable=1",))
    for layer,n,p,local,conf,exact in c.execute("""select layer,count(*),count(distinct pid),
            sum((flags&60)=0),sum((flags&255)=0),sum((flags&511)=0)
            from m.relation_map join pair using(pid) join holo using(hid) group by layer"""):
        by_layer[layer]=dict(copies=n,pairs=p,local=local,register=conf,strict=exact)
    reasons={k:0 for k in FLAGS}
    combos=dict(db.execute("select flags,count(*) from relation_map group by flags"))
    for name,bit in FLAGS.items():
        reasons[name]=sum(n for mask,n in combos.items() if mask&bit)
    require(sum(combos.values())==stats["copies"],"Result count")
    for conn in (ch,db):
        conn.close()
    require(digest(args.source)[0]==pin,"Source changed")
    result=dict(state="VERIFIED_REGISTER_AUDIT",pilot=args.pilot,input_sha=pin,
                geometry_seal=args.seal,chains_sha=build["chains_pin"],mapping_sha=build["sha256"],
                seconds=round(time.monotonic()-start,3),checks=stats,by_layer=by_layer,flags=reasons,
                witness_count=len(probes),atom_table=control,methods=registrations)
    dump(args.out/"verified.json",result)
    print(compact(result))
