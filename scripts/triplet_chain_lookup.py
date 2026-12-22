"""Read full deposited registers for a qualified relation in the frozen candidate set."""
import argparse
import json
from pathlib import Path
import zlib

from triplet_project import compact
from triplet_sources import checked, readonly, require
from triplet_redundancy import open_verified


def open_register(database, geometry, folder, pin):
    receipt=folder/"verified.json"
    checked(receipt,pin)
    proof=json.loads(receipt.read_bytes())
    require(proof["state"]=="VERIFIED_REGISTER_AUDIT" and not proof["pilot"],"Not a verified production-size audit")
    c,g=open_verified(database,geometry,proof["geometry_seal"])
    g.close()
    require(json.loads((geometry/"verified.json").read_bytes())["input_sha"]==proof["input_sha"],"Wrong candidates")
    for key in ("chains","mapping"):
        checked(folder/(key+".sqlite"),proof[key+"_sha"])
    return c,readonly(folder/"chains.sqlite"),readonly(folder/"mapping.sqlite")


def read_chain(ch, eid, asm, model, instance):
    meta=ch.execute("""select c.id,c.label,c.entity,c.author,c.seq,i.operator,c.refs,c.residues,s.monomers
        from instance i join chain c using(eid,model,label) join sequence s on s.id=c.seq
        where i.eid=? and i.assembly=? and i.model=? and i.instance=?""",
        (eid,asm,model,instance)).fetchone()
    require(meta is not None,"Missing receptor instance")
    state={i:[author,name,mask] for i,author,name,mask in json.loads(zlib.decompress(meta[7]))}
    return dict(chain_id=meta[0],eid=eid,assembly=asm,model=model,instance=instance,label=meta[1],
                entity=meta[2],author_chain=meta[3],sequence_id=meta[4],operator=meta[5],
                references=json.loads(meta[6]),deposited=json.loads(meta[8]),observations=state)


def positions(h,a,spans):
    """Yield paired deposited positions, retaining missing or changed residues explicitly."""
    last_h=last_a=0
    for i,j,n in spans:
        require(i>last_h and j>last_a and n>0,"Invalid mapping order")
        for x,y in zip(range(i,i+n),range(j,j+n)):
            require(x<=len(h["deposited"]) and y<=len(a["deposited"]),"Outside sequence")
            hs=h["observations"].get(x)
            at=a["observations"].get(y)
            common=bool(hs and at and hs[2]&at[2]&2)
            same=bool(common and hs[1]==at[1]==h["deposited"][x-1]==a["deposited"][y-1]
                      and hs[1] not in ("X","?","UNK"))
            yield x,y,hs,at,common,same
        last_h,last_a=i+n-1,j+n-1


def get_relation(c,ch,db,pid,q):
    row=c.execute("""select h.sid,h.exp_id,h.identity_json,p.exp_id,cs.assembly,cs.model,
        a.correspondence,m.residues,r.record_no from relation r join pair p using(pid)
        join holo h using(hid) join chain_set cs using(cid) join assignment a using(aid)
        join residue_map m using(mid) where r.pid=? and r.qualified_no=?""",(pid,q)).fetchone()
    require(row is not None,"No such qualified relationship")
    sid,he,identity,ae,assembly,model,assignment,site,k=row
    identity=json.loads(identity)
    result=db.execute("select * from relation_map where pid=? and qualified_no=?",(pid,q)).fetchone()
    require(result is not None,"No audit result")
    chains=[]
    for left,right in json.loads(assignment):
        h=read_chain(ch,he,identity["assembly"],identity["model_scope"][0],left)
        a=read_chain(ch,ae,assembly,model,right)
        reg=db.execute("""select method,nopt,anchors,conflicts,segments,common_ca,common_same_ca,common_backbone
            from bridge b join register r on b.reg=r.id where b.h=? and b.a=? and hseq=? and aseq=?""",
            (h["chain_id"],a["chain_id"],h["sequence_id"],a["sequence_id"])).fetchone()
        require(reg is not None,"Missing register")
        chains.append(dict(holo=h,apo=a,method=reg[0],nopt=reg[1],anchors=reg[2],conflicts=reg[3],
                           segments=json.loads(reg[4]),common_ca=reg[5],same_ca=reg[6],backbone=reg[7]))
    require(sum(v["common_ca"] for v in chains)==result[3] and sum(v["same_ca"] for v in chains)==result[4]
            and sum(v["backbone"] for v in chains)==result[5],"Inconsistent register totals")
    notes=db.execute("select details from findings where pid=? and qualified_no=?",(pid,q)).fetchone()
    return dict(sid=sid,pid=pid,qualified_no=q,record_no=k,flags=result[2],common_ca=result[3],
                same_ca=result[4],common_backbone=result[5],pairs=chains,mapped_site=json.loads(site),
                findings=json.loads(notes[0]) if notes else [])


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("source",type=Path)
    p.add_argument("geometry",type=Path)
    p.add_argument("folder",type=Path)
    p.add_argument("pin")
    p.add_argument("pid",type=int)
    p.add_argument("qualified_no",type=int)
    args=p.parse_args()
    conns=open_register(args.source,args.geometry,args.folder,args.pin)
    print(compact(get_relation(*conns,args.pid,args.qualified_no)))
    for conn in conns:
        conn.close()
