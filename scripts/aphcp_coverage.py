"""A portable one-observation-per-site index over sealed native volumes and labels."""
from contextlib import ExitStack, closing
import json
from pathlib import Path
import re
import sqlite3

from run_triplet_science import open_sidecar, read_annotation, read_adjacency
from triplet_project import fingerprint
from triplet_science import identity
from triplet_sources import checked, readonly, require
from triplet_volumes import Reader, file_key

FORMAT = "aphcp-leads-1"
SCHEMA = """
create table batch(name text primary key, panel text not null, native text not null,
                    native_pin text not null, annotation text not null, n integer not null);
create table lead(
    ordinal integer primary key, sid text not null unique, pid integer not null,
    qualified_no integer not null, hid integer not null unique, shard integer not null,
    batch text not null references batch(name), trial integer not null,
    flags integer not null, layer text not null, role text not null,
    record_no integer not null, receipt_sha text not null, holo_sha text not null,
    apo_sha text not null, holo text not null, apo text not null, ligand text not null,
    signature text not null, unique(pid,qualified_no), unique(batch,trial));
create index lead_by_shard on lead(shard,hid);
"""


def reconcile(db, work, work_sha):
    """Verify two-way identity and restrictions independently of local trial numbers."""
    checked(work, work_sha)
    db.execute("attach ? as frozen", (Path(work).resolve().as_uri()+"?mode=ro&immutable=1",))
    projection = "sid,pid,qualified_no,hid,shard,flags,layer,role,record_no"
    actual = "select "+projection+" from lead"
    expected = "select "+projection+" from frozen.tasks where lead=1"
    count = db.execute("select count(*) from frozen.site").fetchone()[0]
    require(count and db.execute("select count(*),min(ordinal),max(ordinal) from lead").fetchone()
            == (count,1,count), "Lead count or ordinal coverage")
    for left, right in ((actual,expected),(expected,actual)):
        require(not db.execute(left+" except "+right+" limit 1").fetchone(),"Lead set mismatch")
    require(not db.execute("""select sid,pid,q from frozen.site except
                              select sid,pid,qualified_no from lead limit 1""").fetchone(),
            "Not the selected copy")
    require(not db.execute("""select name from batch b left join lead l on b.name=l.batch
                              group by name having count(l.sid)!=b.n or min(trial)!=1
                              or max(trial)!=b.n or b.n<1""").fetchone(),"Batch coverage")
    require(not db.execute("pragma foreign_key_check").fetchone(),"Broken batch reference")
    return count


def local(root, filename):
    p=Path(root)/filename
    require(p.is_absolute() and p.resolve(strict=True)==p and p.is_relative_to(root),
            "Object outside the snapshot")
    return p


def connect(path, pin):
    mark=file_key(path)
    checked(path,pin)
    require(file_key(path)==mark,"Object changed")
    return readonly(path)


class Coverage:
    """Pin the external manifest once. Reuse readers for queries in the same batch."""
    def __init__(self, root, pin):
        self.root=Path(root).resolve(strict=True)
        f=local(self.root,"coverage.json")
        checked(f,pin)
        meta=json.loads(f.read_bytes())
        require(meta["format"]==FORMAT and meta["scope"]=="STAGED_STRUCTURAL_ONLY","Wrong snapshot")
        self.path=local(self.root,"coverage.sqlite")
        self.mark=file_key(self.path)
        self.db=connect(self.path,meta["index"])
        self.db.row_factory=sqlite3.Row
        self.name=None
        self.stack=ExitStack()

    def close(self):
        self.stack.close()
        self.db.close()

    def _activate(self,name):
        if self.name==name:
            return
        require(re.fullmatch(r"b[0-9]+",name),"Unexpected batch")
        meta=self.db.execute("select * from batch where name=?",(name,)).fetchone()
        require(meta and re.fullmatch(r"volumes/[a-f0-9]{64}\.json",meta["native"]),
                "Unrecognized batch manifest")
        base=local(self.root,name)
        with ExitStack() as stack:
            vol=local(base,"volumes")
            local(vol,"objects")
            f=local(base,meta["native"])
            r=stack.enter_context(closing(Reader(vol,f,meta["native_pin"])))
            require(r.meta["records"]==meta["n"] and r.meta["parameters"]["panel"]==meta["panel"],
                    "Native batch mismatch")
            ann=local(base,"science")
            local(ann,"summary.json")
            path=local(ann,"science.sqlite")
            mark=file_key(path)
            labels=stack.enter_context(closing(open_sidecar(ann,meta["annotation"],r.meta["index"])))
            self.stack.close()
            self.stack=stack.pop_all()
            self.name,self.reader,self.labels,self.side,self.side_mark=name,r,labels,path,mark

    def get(self, sid, *, expected=None):
        """Return observation, native CIF bytes by role, descriptive labels and peptide evidence."""
        require(file_key(self.path)==self.mark,"Coverage catalog changed")
        x=self.db.execute("select * from lead where sid=?",(sid,)).fetchone()
        require(x is not None,"Site not in this coverage snapshot")
        key=(sid,x["pid"],x["qualified_no"])
        require(expected is None or key==tuple(expected),"Not the requested observation")
        self._activate(x["batch"])
        require(file_key(self.side)==self.side_mark,"Sidecar changed")
        obs,parts=self.reader.get(*key)
        a=read_annotation(self.labels,*key)
        z=read_adjacency(self.labels,*key)
        src=obs["evidence"]["source"]
        require(a["assignment"]==identity(obs) and a["key"]==[x["trial"],*key]
                and obs["trial"]==x["trial"] and obs["flags"]==a["flags"]==x["flags"]
                and obs["motion"]==a["motion"] and obs["scope"]==a["scope"]
                and a["record_no"]==x["record_no"]
                and all(src[k]==x[k] for k in ("record_no","role","layer","receipt_sha","holo_sha","apo_sha"))
                and (z is not None)==(x["layer"]=="complex_peptide")
                and ("context" in a)==(obs["motion"]=="measured")
                and obs["assets"]==a["assets"]=={k:x[k] for k in ("apo","holo","ligand")},
                "Broken site reference or restriction")
        ref=self.reader.catalog.execute("select record from selected where sid=? and pid=? and q=?",key).fetchone()
        require(ref and fingerprint([key,ref[0],a,z])==x["signature"],"Evidence mismatch")
        return obs,parts,a,z
