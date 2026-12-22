"""Immutable relation ledger and partitioned native work plan. Does not issue structures."""
import argparse
from contextlib import closing
import json
from pathlib import Path
import sqlite3
import time

from triplet_sources import checked, digest, dump, readonly, require
from triplet_manifest import check_seal


def scalar(c,sql):
    return c.execute(sql).fetchone()[0]


def preflight(args):
    checked(args.pins,args.pin_sha)
    pins=json.loads(args.pins.read_bytes())
    require(len(pins)==8,"Expected eight signed inputs")
    for name,sha in pins.items():
        checked(name,sha)
    files={Path(p).name:Path(p) for p in pins}
    base=files["candidates.sqlite"]
    source=check_seal(base,files["acceptance.json"],pins[str(files["acceptance.json"])],args.closeout)
    require(source["sha256"]==pins[str(base)],"Different release")
    return files


def attach(c,files):
    for name,k in [("candidates","src"),("mapping","reg"),("numbering","num"),("groups","geo")]:
        c.execute("attach ? as "+k,(files[name+".sqlite"].as_uri()+"?mode=ro&immutable=1",))


def build(c):
    c.executescript("""
    pragma temp_store=memory;
    pragma cache_size=-300000;
    create table work(pid integer, q integer, hid integer not null, record_no integer not null,
      cid integer not null, aid integer not null, mid integer not null, flags integer not null,
      base integer not null, tier integer, primary key(pid,q)) without rowid;
    insert into work
    select r.pid,r.qualified_no,p.hid,r.record_no,r.cid,r.aid,r.mid,v.flags,
           coalesce(x.base_no,r.qualified_no),n.tier
    from src.relation r join src.pair p using(pid) join reg.relation_map v using(pid,qualified_no)
    left join geo.pair_geometry x using(pid,qualified_no) left join num.conflicts n using(pid,qualified_no)
    order by r.pid,r.qualified_no;
    create index grouped on work(hid,pid,base,q);
    create index by_copy on work(cid);
    create table site(hid integer primary key,sid text unique,layer text,chem text,role text,shard integer,
      pid integer,q integer,route text);
    insert into site
    select h.hid,h.sid,h.layer,h.chemistry,h.role,cast((h.hid-1)/256 as integer),
      t.pid,t.q,case when (t.flags&255)!=0 then 'structure_only'
                    when not t.first_pair then 'alternate_pair'
                    when t.q>0 then 'alternate_copy' else 'first' end
    from (select w.hid,w.pid,w.q,w.flags,p.first_pair,
      row_number() over (partition by w.hid order by (w.flags&255)!=0,
                        p.first_pair desc,w.pid,w.q) as pos
      from work w join src.pair p using(pid) where w.q=w.base) t
    join src.holo h using(hid) where t.pos=1;
    create index by_shard on site(shard,hid);
    create index by_chem on site(chem);
    create view tasks as select s.shard,s.sid,s.layer,s.role,s.chem,s.route,w.hid,w.pid,
      w.q qualified_no,w.base,w.record_no,w.cid,w.aid,w.mid,w.flags,w.tier,
      (w.pid=s.pid and w.q=s.q) lead,
      case when (w.flags&255)!=0 then 'restricted'
           when w.q=w.base then 'primary' else 'image' end as mode
      from work w join site s using(hid);
    create view restrictions as select *,
      case when flags&8 then 'local_ambiguous' when flags&32 then 'missing_ca'
           when flags&64 then 'residue_identity' when flags&2 and tier=2 then 'reference_same_trace'
           when flags&2 and tier=1 then 'reference_numbering' when flags&2 then 'reference_sequence'
           when flags&1 then 'tied' else 'other' end as reason
      from tasks where (flags&255)!=0;
    create table metadata(key text primary key,value text) without rowid;
    """)


def validate(c):
    require(c.execute("pragma main.integrity_check").fetchall()==[("ok",)],"Ledger integrity")
    n=scalar(c,"select count(*) from work")
    require(n==scalar(c,"select count(*) from src.relation")==scalar(c,"select count(*) from reg.relation_map"),
            "Relation count")
    require(scalar(c,"select count(*) from site")==scalar(c,"select count(*) from src.holo"),
            "Lost site")
    require(scalar(c,"""select count(*) from work w
        join src.relation r on r.pid=w.pid and r.qualified_no=w.q
        join reg.relation_map v on v.pid=w.pid and v.qualified_no=w.q
        join src.pair p on p.pid=w.pid
        join work b on w.pid=b.pid and b.q=w.base
        left join geo.pair_geometry g on g.pid=w.pid and g.qualified_no=w.q
        left join num.conflicts x on x.pid=w.pid and x.qualified_no=w.q
        where w.hid=p.hid and w.record_no=r.record_no and w.cid=r.cid and w.aid=r.aid
          and w.mid=r.mid and w.flags=v.flags and b.base=b.q and b.hid=w.hid
          and (w.flags&255)=(b.flags&255) and w.base=coalesce(g.base_no,w.q)
          and (w.tier is x.tier) and ((w.flags&2)!=0)=(x.tier is not null)""")==n,"Bad reference or base")
    require(scalar(c,"""select count(*) from site s join work w on s.pid=w.pid and w.q=s.q
        join src.holo h on h.hid=s.hid
        where w.hid=s.hid and h.sid=s.sid and s.role=h.role and s.chem=h.chemistry
        and s.layer=h.layer and w.q=w.base
        and ((w.flags&255)=0 or not exists(select 1 from work t where t.hid=w.hid and not(t.flags&255)))""")
        ==scalar(c,"select count(*) from site"),"Invalid lead")
    metrics={}
    for tag,query in {
        "routes":"select route,count(*) from site group by route",
        "types":"select layer,route,count(*) from site group by layer,route",
        "work":"select mode,count(*),count(distinct pid),count(distinct hid) from tasks group by mode",
        "limits":"""select reason,count(*),count(distinct pid),count(distinct hid),
           sum(q.base=q.qualified_no),count(distinct case when route='structure_only' then hid end)
           from restrictions q group by reason""",
        "layers":"select layer,mode,count(*),sum(lead) from tasks group by layer,mode",
        "shards":"select shard,count(distinct hid),count(*),sum(mode='primary'),sum(lead) from tasks group by shard",
    }.items():
        metrics[tag]=c.execute(query).fetchall()
    return metrics


def main(args):
    begin=time.monotonic()
    files=preflight(args)
    out=args.out
    tmp=out.with_suffix(".building")
    seal=out.with_suffix(".json")
    require(not any(f.exists() for f in (out,tmp,seal)),"New destination required")
    with tmp.open("xb"):
        pass
    with closing(sqlite3.connect(tmp)) as c:
        attach(c,files)
        build(c)
        c.execute("insert into metadata values('inputs',?)",(args.pin_sha,))
        c.commit()
    with closing(readonly(tmp)) as c:
        attach(c,files)
        metrics=validate(c)
    preflight(args)
    tmp.rename(out)
    out.chmod(0o400)
    dump(seal,dict(status="INDEX_ONLY",sha256=digest(out)[0],inputs=args.pin_sha,
                   code=digest(__file__)[0],elapsed=time.monotonic()-begin,metrics=metrics))
    print(metrics["work"],metrics["routes"],metrics["limits"])


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--pins",type=Path,required=True)
    p.add_argument("--pin-sha",required=True)
    p.add_argument("--closeout",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    main(p.parse_args())
