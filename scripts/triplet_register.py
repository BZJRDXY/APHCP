"""Full receptor registers independent of pocket evidence, keyed to an immutable candidate snapshot."""
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from itertools import groupby
import json
import time
import zlib

import Bio
from Bio.Align import PairwiseAligner
import numpy as np

from triplet_chain_map import create, finish
from triplet_project import compact
from triplet_sources import checked, digest, readonly, require


PILOT = (1,2,23,1421)
# Enumerate all optima in this snapshot (observed maximum 252). Remain fail-closed
# for larger searches rather than committing the arbitrary first optimal path.
MAX_TIES = 256
SCORING = dict(mode="global",match_score=3,mismatch_score=-2,open_gap_score=-8,extend_gap_score=-1)
SCHEMA = """
create table register(id integer primary key, hseq integer, aseq integer, method text, nopt integer,
    matched integer, identical integer, anchors integer, conflicts integer, segments text not null);
create table bridge(h integer,a integer,reg integer, common_ca integer, common_same_ca integer,
    common_backbone integer, primary key(h,a)) without rowid;
create table relation_map(pid integer,qualified_no integer, flags integer, common_ca integer,
    same_ca integer, backbone integer,h_observed integer,a_observed integer,site_n integer,
    primary key(pid,qualified_no)) without rowid;
create table findings(pid integer,qualified_no integer,details text,primary key(pid,qualified_no)) without rowid;
"""
FLAGS = {"ambiguous":1,"ref_conflict":2,"local_disagreement":4,"local_unresolved":8,
         "source_mismatch":16,"site_no_ca":32,"multi_identity":64,"no_common_ca":128,
         "construct_difference":256,"nonunique_author":512,"missing_backbone":1024,
         "alternate_site":2048,"monomer_change":4096}
# Strict common sequence subset for sensitivity reporting, not a qualification filter.
BLOCK = 511


def mapped(segments):
    return {i+k:j+k for i,j,n in segments for k in range(n)}


def runs(items):
    out = []
    for i,j in sorted(items):
        if out and (i,j)==(out[-1][0]+out[-1][2],out[-1][1]+out[-1][2]):
            out[-1][2]+=1
        else:
            out.append([i,j,1])
    return out


def anchors(hrefs, arefs):
    """Equal-length, same accession deposited ranges only. Not a SIFTS substitution."""
    out = set()
    for acc,l,h,u,v in hrefs:
        for name,al,ah,au,av in arefs:
            if acc!=name or min(v,av)<max(u,au):
                continue
            lo,hi = max(u,au),min(v,av)
            out.add((l+lo-u,al+lo-au,hi-lo+1))
    return tuple(sorted(out))


def contained(x,y):
    if len(x)>len(y):
        return None
    text = "|".join(["",*y,""])
    token = "|".join(["",*x,""])
    ix = text.find(token)
    if ix<0 or text.find(token,ix+1)>=0:
        return None
    return text[:ix].count("|")+1


def optimal(h,a):
    # Strong cases use exact deposited monomers including modifications.
    if h == a:
        return "identical",1,[[[1,1,len(h)]]]
    if len(h)!=len(a):
        short,long = (h,a) if len(h)<len(a) else (a,h)
        k = contained(short,long)
        if k:
            return "contained",1,[[[1,k,len(h)] if short is h else [k,1,len(a)]]]
    alphabet = {k:i for i,k in enumerate(sorted(set(h)|set(a)))}
    def encode(seq):
        return np.array([alphabet[x] for x in seq],dtype=np.int32)
    if len(h)*len(a)>25_000_000:
        return "size_pending",-1,[]
    result = PairwiseAligner(**SCORING).align(encode(h),encode(a))
    try:
        count = len(result)
    except OverflowError:
        count = -1
    if count<1 or count>MAX_TIES or count*min(len(h),len(a))>500000:
        return "tie_limit",count,[]
    choices = []
    for item in result:
        hblocks,ablocks = item.aligned
        choices.append([[int(i)+1,int(j)+1,int(k)-int(i)] for (i,k),(j,_) in zip(hblocks,ablocks)])
    return ("unique" if len(choices)==1 else "tied"),count,choices


def resolve(h,a,refs,choices=None):
    method,nopt,candidates = choices if choices is not None else optimal(h,a)
    ref = {(x+k,y+k) for x,y,n in refs for k in range(n)}
    if not candidates:
        return method,nopt,0,0,len(ref),0,[]
    sets = [set(mapped(s).items()) for s in candidates]
    if len(sets)>1 and ref:
        agree = [s for s in sets if ref<=s]
        if agree:
            sets = agree
            if len(sets)==1:
                method="resolved_by_register"
    common = set.intersection(*sets)
    # Compare only pairs shared across all surviving optima. Never let a site pick an alignment.
    conflict = len(ref-common)
    n_same = sum(h[i-1]==a[j-1] and h[i-1] not in ("UNK","X","?") for i,j in common)
    return method,nopt,len(common),n_same,len(ref),conflict,runs(common)


def init_seq(path):
    global SEQ
    SEQ={i:json.loads(val) for i,val in readonly(path).execute("select * from sequence")}


def calc(job):
    (hs,as_), keys = job
    h,a=SEQ[hs],SEQ[as_]
    choices=optimal(h,a)
    return [(rid,hs,as_,*resolve(h,a,ref,choices)) for rid,ref in keys]


def chain_db(args,pin):
    report=json.loads((args.out/"chains.json").read_bytes())
    require(report["input_sha"]==pin and report["pilot"]==args.pilot, "Different chain snapshot")
    path=args.out/"chains.sqlite"
    checked(path,report["sha256"])
    return readonly(path)


def stream(c,pilot):
    where = " where p.hid in (1,2,23,1421)" if pilot else ""
    return c.execute("""select r.pid,r.qualified_no,p.hid,p.exp_id,r.cid,r.aid,r.mid from relation r
        join pair p using(pid)""" +where+" order by r.pid,r.qualified_no")


class Context:
    def __init__(self,c,ch,pilot):
        self.holo = {}
        for hid,e,js in c.execute("select hid,exp_id,identity_json from holo"):
            if pilot and hid not in PILOT:
                continue
            i=json.loads(js)
            self.holo[hid] = (e,i["assembly"],i["model_scope"][0])
        self.apo = {cid:(e,a,m) for cid,e,a,m in c.execute("select cid,exp_id,assembly,model from chain_set")}
        self.slot = {(e,a,m,inst):idx for e,a,m,inst,idx in ch.execute("""
            select eid,assembly,model,instance,chain.id from instance join chain using(eid,model,label)""")}
        self.seqs = {i:(seq,tuple(map(tuple,json.loads(refs)))) for i,seq,refs in
                     ch.execute("select id,seq,refs from chain")}
        self.assignments = {aid:tuple(map(tuple,json.loads(js))) for aid,js in
                            c.execute("select aid,correspondence from assignment")}

    def links(self,hid,ae,cid,aid):
        key1,key2 = self.holo[hid],self.apo[cid]
        require(ae==key2[0],"Wrong Apo entry")
        return [(h,a,self.slot[(*key1,h)],self.slot[(*key2,a)]) for h,a in self.assignments[aid]]


def prepare(c,ch,ctx,db,args):
    pairs = set()
    for pid,i,hid,ae,cid,aid,mid in stream(c,args.pilot):
        pairs.update((x,y) for h,a,x,y in ctx.links(hid,ae,cid,aid))
    seqs = defaultdict(list)
    source_to_map, ids = {},{}
    for h,a in sorted(pairs):
        hs,hr=ctx.seqs[h]
        as_,ar=ctx.seqs[a]
        key=(hs,as_,anchors(hr,ar))
        if key not in ids:
            ids[key]=len(ids)+1
            seqs[hs,as_].append((ids[key],key[2]))
        source_to_map[h,a]=ids[key]
    print("chain_pairs",len(pairs),"sequence_pairs",len(seqs),"alignments",len(ids),flush=True)
    del pairs,ids
    with ProcessPoolExecutor(max_workers=args.workers,initializer=init_seq,initargs=(args.out/"chains.sqlite",)) as pool:
        for i,rows in enumerate(pool.map(calc,seqs.items(),chunksize=32)):
            db.executemany("insert into register values(?,?,?,?,?,?,?,?,?,?)",
                           ((*r[:-1],compact(r[-1])) for r in rows))
            if (i+1)%25000==0:
                print("aligned",i+1,flush=True)
    return source_to_map


def sequence_status(method,matched,same,conflict,h,a):
    flags=0
    if method in ("tied","tie_limit","size_pending"):
        flags |= FLAGS["ambiguous"]
    if conflict:
        flags |= FLAGS["ref_conflict"]
    # Keep a separate diagnostic, never a replacement for upstream eligibility.
    if not matched or same != matched or matched != min(h,a):
        flags |= FLAGS["construct_difference"]
    return flags


def coord_state(rows,seq):
    positions={}
    ca=bb=same=visible=flags=0
    authors=set()
    for k,author,comp,state in rows:
        positions[k]=(author,comp,state)
        if state==16:
            flags |= FLAGS["multi_identity"]
            continue
        if author in authors:
            flags |= FLAGS["nonunique_author"]
        authors.add(author)
        if state&1:
            visible+=1
        if state&2:
            ca |= 1<<k
            if seq[k-1]==comp and comp not in ("X","UNK","?"):
                same |= 1<<k
        if state&4:
            bb |= 1<<k
        if seq[k-1]!=comp:
            flags |= FLAGS["multi_identity"]
    return positions,ca,same,bb,visible,flags


def count_shared(left,right,runs_):
    common=identical=backbone=0
    for i,j,n,shared in runs_:
        mask=(1<<n)-1
        common += ((left[1]>>i)&(right[1]>>j)&mask).bit_count()
        identical += ((left[2]>>i)&(right[2]>>j)&shared).bit_count()
        backbone += ((left[3]>>i)&(right[3]>>j)&mask).bit_count()
    return common,identical,backbone


def check_local(x,y,hm,am,hc,ac,hi,ai,segments):
    flags=0
    left=x[0].get(hi)
    right=y[0].get(ai)
    if not left or not right or left[:2]!=(str(hm),hc) or right[:2]!=(str(am),ac):
        flags |= FLAGS["source_mismatch"]
    if left and right:
        if not (left[2]&right[2]&2):
            flags |= FLAGS["site_no_ca"]
        if not (left[2]&right[2]&4):
            flags |= FLAGS["missing_backbone"]
        if (left[2]|right[2])&8:
            flags |= FLAGS["alternate_site"]
        if left[1]!=right[1]:
            flags |= FLAGS["monomer_change"]
    for i,j,n,shared in segments:
        if i<=hi<i+n:
            if j+(hi-i)!=ai:
                flags |= FLAGS["local_disagreement"]
            break
    else:
        flags |= FLAGS["local_unresolved"]
    return flags


def unpack_register(method,matched,identical,conflict,segments,h,a):
    flags=sequence_status(method,matched,identical,conflict,len(h),len(a))
    parsed=[]
    for i,j,n in segments:
        if matched==identical:
            shared=(1<<n)-1
        else:
            shared=sum(1<<k for k in range(n) if h[i-1+k]==a[j-1+k] and h[i-1+k] not in ("X","UNK","?"))
        parsed.append((i,j,n,shared))
    return parsed,flags


def measure(c,ch,ctx,db,args,reg_ids):
    seq={sid:json.loads(text) for sid,text in ch.execute("select * from sequence")}
    paths={k:unpack_register(method,n,s,conflict,json.loads(rows),seq[x],seq[y])
           for k,x,y,method,_,n,s,_,conflict,rows in db.execute("select * from register")}
    @lru_cache(maxsize=180000)
    def chain(k):
        blob=ch.execute("select residues from chain where id=?",(k,)).fetchone()[0]
        return coord_state(json.loads(zlib.decompress(blob)),seq[ctx.seqs[k][0]])
    @lru_cache(maxsize=220000)
    def site(mid):
        return json.loads(c.execute("select residues from residue_map where mid=?",(mid,)).fetchone()[0])
    stats=Counter()
    started=time.monotonic()
    cached={}
    for pid,q,hid,ae,cid,aid,mid in stream(c,args.pilot):
        flags=common=same=backbone=hvisible=avisible=0
        links=ctx.links(hid,ae,cid,aid)
        endpoints={}
        source=[]
        for h,a,x,y in links:
            reg=reg_ids[x,y]
            segments,warning=paths[reg]
            left,right=chain(x),chain(y)
            if (x,y) not in cached:
                cached[x,y]=count_shared(left,right,segments)
                db.execute("insert into bridge values(?,?,?,?,?,?)",(x,y,reg,*cached[x,y]))
            ca_n,id_n,bb_n=cached[x,y]
            flags |= warning|left[5]|right[5]
            if not ca_n:
                flags |= FLAGS["no_common_ca"]
            common+=ca_n
            same+=id_n
            backbone+=bb_n
            hvisible+=left[4]
            avisible+=right[4]
            endpoints[h,a]=(left,right,segments)
        pocket=site(mid)
        seen=set()
        for n,(h,hi,hm,hc,a,ai,am,ac) in enumerate(pocket):
            if h is None and a is None:
                require(len(endpoints)==1,"Implicit multichain site")
                h,a=next(iter(endpoints))
            left,right,segments=endpoints[h,a]
            seen.add((h,a))
            sub=check_local(left,right,hm,am,hc,ac,hi,ai,segments)
            flags |= sub
            if sub & (4|8|16|32):
                source.append([n,sub])
        require(seen==endpoints.keys(), "Missing pocket side")
        if source:
            db.execute("insert into findings values(?,?,?)",(pid,q,compact(source)))
        db.execute("insert into relation_map values(?,?,?,?,?,?,?,?,?)",
                   (pid,q,flags,common,same,backbone,hvisible,avisible,len(pocket)))
        stats["copies"]+=1
        stats["chains"]+=len(links)
        stats["site_residues"]+=len(pocket)
        stats["common_ca"]+=common
        stats["same_ca"]+=same
        stats["consistent"]+=int(not(flags & BLOCK))
        if stats["copies"]%200000==0:
            print("measured",stats["copies"],stats["consistent"],round(time.monotonic()-started,2),flush=True)
    require(len(cached)==len(reg_ids),"Chain coverage")
    return stats


def build(c,args,pin):
    start=time.monotonic()
    ch=chain_db(args,pin)
    ctx=Context(c,ch,args.pilot)
    path=args.out/"mapping.building"
    db=create(path,SCHEMA)
    lookup=prepare(c,ch,ctx,db,args)
    align_time=round(time.monotonic()-start,3)
    print("aligned",len(lookup),align_time,flush=True)
    stats=measure(c,ch,ctx,db,args,lookup)
    stats.update(chain_pairs=len(lookup),registers=db.execute("select count(*) from register").fetchone()[0])
    ch.close()
    finish(db,path,dict(stats=stats,align_seconds=align_time,seconds=round(time.monotonic()-start,3),
                        input_sha=pin,pilot=args.pilot,flags=FLAGS,block=BLOCK,scoring=SCORING,max_ties=MAX_TIES,
                        bio=Bio.__version__,chains_pin=digest(args.out/"chains.sqlite")[0]))
