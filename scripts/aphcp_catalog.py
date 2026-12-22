"""Version-pinned native catalog. Original leads and increments have disjoint keys."""
from collections import OrderedDict
from contextlib import closing
import json
from pathlib import Path
import re
import sqlite3
import zlib

from aphcp_coverage import Coverage, connect, local
from aphcp_observations import Native, signature
from triplet_project import fingerprint
from triplet_sources import checked, require
from triplet_volumes import file_key

FORMAT = "aphcp-multivolume-1"
SCHEMA = """
create table observation(id integer primary key, sid text not null,pid integer not null,
 q integer not null, batch text not null,trial integer not null,record_no integer not null,
 layer text not null, role text not null,flags integer not null,
 pdb text not null,sha text not null,assembly text not null,model integer not null,
 correspondence text not null,site blob not null,annotation text,receipt text not null,
 signature text not null,decision text,issues integer, risk integer,
 comparison blob,unique(pid,q),unique(batch,trial));
create index osite on observation(sid,pid,q);
create index oexp on observation(pdb,assembly,model);
create index opinions on observation(issues,decision);
create table support(id integer,chain text,seq integer,atom text,direction text,unflagged integer,
 primary key(id,chain,seq,atom,direction),foreign key(id) references observation) without rowid;
create index atom_key on support(chain,seq,atom,direction);
create table outcome(sid text primary key,layer text,category text,reason text,screened integer,
 clear_candidates integer, status text,added integer,clear_added integer);
"""


def check_edge(sid, lead, row, edge):
    require(sid == edge["sid"] and edge["left"] == f"{lead[0]}.{lead[1]}"
            and edge["right"] == f"{row[0]}.{row[1]}" and tuple(lead)!=tuple(row),
            "Wrong reference for direct comparison")
    for w in edge["witness"]:
        if w["supported"]:
            require(w["previous"]=="measured_without_same_key" and not w["prior_key"]
                    and w["direct"]=="same_direction" and not any(edge["reg"]),
                    "Unsupported novelty")


class Catalog:
    """Use one handle per process. Version is required even for a known observation."""
    def __init__(self, root, pin, parent=None, cache=4):
        require(1 <= cache <= 40,"Invalid cache size")
        self.root = Path(root).resolve(strict=True)
        seal = local(self.root,"catalog.json")
        checked(seal,pin)
        self.meta = json.loads(seal.read_bytes())
        require(self.meta["format"]==FORMAT and self.meta["scope"]=="STAGED_STRUCTURAL_ONLY",
                "Unsupported database")
        self.base = self.meta["base"]
        self.version = fingerprint(self.meta)
        self.limit = cache
        self.active = OrderedDict()
        self.path = local(self.root,"catalog.sqlite")
        self.mark = file_key(self.path)
        self.db = connect(self.path,self.meta["index"])
        self.db.row_factory = sqlite3.Row
        self.parent = None
        try:
            if parent is not None:
                with closing(Coverage(parent,self.base)) as db:
                    self.parent = db.root
        except BaseException:
            self.db.close()
            raise

    def close(self):
        while self.active:
            self.active.popitem()[1].close()
        self.db.close()

    def _check(self):
        require(file_key(self.path)==self.mark,"Catalog changed")

    def _reader(self,batch):
        if batch not in self.active:
            require(re.fullmatch(r"b[0-9]+|r[0-9]+|pilot",batch),"Unknown batch")
            if len(self.active)>=self.limit:
                self.active.popitem(last=False)[1].close()
            if batch.startswith("b"):
                require(self.parent is not None,"Parent not mounted")
                self.active[batch] = Coverage(self.parent,self.base)
            else:
                self.active[batch] = Native(local(self.root,batch),self.meta["batches"][batch])
        self.active.move_to_end(batch)
        return self.active[batch]

    def keys(self,sid):
        return self.search(sid=sid)

    def search(self, *, sid=None, pdb=None, assembly=None, model=None, copy=None,
               residue=None, decision=None, issues=None, sha=None, layer=None, role=None):
        """Return exact keys. Receptor fields refer to the Apo side of a pocket."""
        self._check()
        params=[]
        terms=[]
        for col,v in (("sid",sid),("pdb",pdb),("assembly",assembly),("model",model),
                      ("decision",decision),("issues",issues),("sha",sha),("layer",layer),("role",role)):
            if v is not None:
                terms.append(col+"=?")
                params.append(v)
        if not self.parent:
            terms.append("batch not like 'b%'")
        sql="select sid,pid,q,batch"
        if copy is not None or residue is not None:
            sql+=",site,correspondence"
        sql+=" from observation where "+(" and ".join(terms) or "1")
        sql+=" order by sid,(batch not like 'b%'),pid,q"
        keys=[]
        for x in self.db.execute(sql,params):
            if copy is not None or residue is not None:
                pairs=json.loads(x["correspondence"])
                sites=json.loads(zlib.decompress(x["site"]))
                if not any((copy is None or (v[4] if v[4] is not None else pairs[0][1])==copy)
                           and (residue is None or residue==v[5]) for v in sites):
                    continue
            keys.append((self.base if x["batch"].startswith("b") else self.version,*x[:3]))
        return keys

    def _locate(self,version,sid,pid,q):
        self._check()
        require(type(q) is int and q>=0 and type(pid) is int,"Invalid key")
        x=self.db.execute("select * from observation where pid=? and q=?",(pid,q)).fetchone()
        require(x and sid==x["sid"],"Wrong observation")
        base=x["batch"].startswith("b")
        require(version==(self.base if base else self.version),"Wrong version")
        require(not base or self.parent is not None,"Parent not mounted")
        return x

    def get(self,version,sid,pid,q):
        x=self._locate(version,sid,pid,q)
        reader=self._reader(x["batch"])
        key=sid,pid,q
        if version==self.base:
            result=reader.get(sid,expected=key)
        else:
            result=reader.get(key)
            require(signature(result[0],result[2],result[3])==x["signature"],"Annotation mismatch")
        rec=result[0]
        src=rec["evidence"]["source"]
        require(rec["trial"]==x["trial"] and rec["flags"]==x["flags"] and
                all(src[k]==x[k] for k in ("record_no","role","layer")) and
                src["apo_sha"]==x["sha"] and src["receipt_sha"]==x["receipt"] and
                src["mapped_site"]==zlib.decompress(x["site"]).decode() and
                src["correspondence"]==x["correspondence"] and src["apo_model"]==x["model"]
                and src["apo_pdb"]==x["pdb"] and src["apo_assembly"]==x["assembly"],
                "Mismatch to catalog")
        return result

    def comparison(self,version,sid,pid,q):
        x=self._locate(version,sid,pid,q)
        if version==self.base:
            return None
        edge=json.loads(zlib.decompress(x["comparison"]))
        lead=self.db.execute("select pid,q from observation where sid=? and batch like 'b%'",(sid,)).fetchone()
        check_edge(sid,lead,(pid,q),edge)
        return edge

    def batch(self,keys):
        loc=[(self._locate(*k)["batch"],i,k) for i,k in enumerate(keys)]
        out=[None]*len(loc)
        for _,i,k in sorted(loc):
            out[i]=self.get(*k)
        return out
