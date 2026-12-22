"""Content-addressed immutable volumes with an exact, version-local observation index."""
import gzip
import hashlib
import json
import os
from pathlib import Path
import re
import sqlite3
import tempfile
import zlib

from triplet_sources import checked, digest, readonly, require
from triplet_project import compact, fingerprint


CATALOG="""
create table location(hash text primary key,pack text not null) without rowid;
create table selected(pid integer,q integer,sid text,trial integer unique,arm text,
 layer text,role text,chem text,flags integer,record text,source text,
 primary key(pid,q)) without rowid;
create index by_sid on selected(sid);
create index by_chem on selected(chem);
create index by_source on selected(source);
create table progress(seq integer primary key,hash text not null,rows integer,stats text);
create table config(id integer primary key,parameters text not null);
"""
PACK="""
create table block(hash text primary key,kind text not null,data blob not null);
"""


def file_key(path):
    s=path.stat()
    return s.st_dev,s.st_ino,s.st_size,s.st_mtime_ns,s.st_ctime_ns


def object_path(root,sha):
    require(re.fullmatch("[a-f0-9]{64}",sha) is not None,"Bad digest")
    path=root/"objects"/(sha+".sqlite")
    require(path.resolve().parent==root.resolve()/"objects" and not path.is_symlink(),"Unexpected object path")
    return path


def publish(src,root):
    with src.open("rb") as f:
        os.fsync(f.fileno())
    pin=digest(src)[0]
    path=object_path(root,pin)
    if path.exists():
        checked(path,pin)
    else:
        src.chmod(0o400)
        os.link(src,path)
    src.unlink()
    if os.name=="nt":
        return pin
    fd=os.open(path.parent,os.O_RDONLY)
    try:
        os.fsync(fd)
    finally:
        os.close(fd)
    return pin


def new_file(root):
    fd,path=tempfile.mkstemp(dir=root,prefix="staging-",suffix=".sqlite")
    os.close(fd)
    return Path(path)


def member_key(item):
    return item["pid"],item["qualified_no"]


def scientific_id(item):
    return fingerprint([item[k] for k in ("sid","pid","qualified_no","cid","role","layer","chem","flags","apo","pdb")])


def put_record(pack,catalog,result):
    item,pieces,data,_=result
    def add(h,kind,b):
        if not catalog.execute("select 1 from location where hash=?",(h,)).fetchone():
            pack.execute("insert or ignore into block values(?,?,?)",(h,kind,b))
        return h
    parts={k:add(t[0],"cif",t[-1]) for k,t in zip(("holo","apo","ligand"),pieces)}
    # Keep complete evidence and original per-instance identity. Reuse identical evidence blocks only.
    refs={k:add(hashlib.sha256(b).hexdigest(),"evidence",b) for k,b in data.items()}
    content=dict(identity=scientific_id(item),assets=parts,evidence=refs)
    raw=compact(content).encode()
    return add(hashlib.sha256(raw).hexdigest(),"observation",raw)


def select_record(catalog,item,key):
    catalog.execute("insert into selected values(?,?,?,?,?,?,?,?,?,?,?)",
                    (*member_key(item),item["sid"],item["trial"],item["arm"],item["layer"],item["role"],
                     item["chem"],item["flags"],key,scientific_id(item)))


def commit_batch(root,catalog,seq,items,computed,inherited,stats):
    """Publish an immutable pack before committing its index. Unreferenced packs are inert."""
    todo={}
    if computed:
        tmp=new_file(root)
        pack=sqlite3.connect(tmp)
        try:
            pack.executescript(PACK)
            with pack:
                for result in computed:
                    key=member_key(result[0])
                    require(key not in todo and key not in inherited,"Duplicate result")
                    todo[key]=put_record(pack,catalog,result)
            hashes=pack.execute("select hash from block order by hash").fetchall()
            require(pack.execute("pragma integrity_check").fetchone()==("ok",),"Damaged new pack")
        finally:
            pack.close()
        pin=publish(tmp,root)
    require(set(todo)|set(inherited)=={member_key(i) for i in items},"Missing batch members")
    with catalog:
        if computed:
            catalog.executemany("insert into location values(?,?)",((h,pin) for h, in hashes))
        for item in items:
            key=member_key(item)
            select_record(catalog,item,todo[key] if key in todo else inherited[key])
        catalog.execute("insert into progress values(?,?,?,?)",(seq,fingerprint(items),len(items),compact(stats)))


class Reader:
    """Caller pins the snapshot. Only its selected keys can be returned."""
    def __init__(self,root,manifest,pin):
        checked(manifest,pin)
        self.meta=json.loads(manifest.read_bytes())
        require(self.meta["status"]=="NATIVE_VOLUMES_1","Unsealed volume set")
        self.root=root
        self.opened={}
        self.seen={}
        index=object_path(root,self.meta["index"])
        self.index=index
        self.mark=file_key(index)
        checked(index,self.meta["index"])
        self.catalog=readonly(index)
        require(self.catalog.execute("select parameters from config where id=1").fetchone()[0]==
                compact(self.meta["parameters"]),"Catalog mismatch")

    def close(self):
        for d in self.opened.values():
            d.close()
        self.catalog.close()

    def pack(self,pin):
        path=object_path(self.root,pin)
        mark=file_key(path)
        if pin not in self.seen:
            checked(path,pin)
            require(mark==file_key(path),"Pack changed")
            self.seen[pin]=mark
        require(mark==self.seen[pin],"Pack changed during use")
        if pin not in self.opened:
            if len(self.opened)>=16:
                self.opened.pop(next(iter(self.opened))).close()
            self.opened[pin]=readonly(path)
        return self.opened[pin]

    def read(self,h,kind):
        loc=self.catalog.execute("select pack from location where hash=?",(h,)).fetchone()
        require(loc,"Missing object pointer")
        db=self.opened.get(loc[0])
        if db is None:
            db=self.pack(loc[0])
        else:
            require(file_key(self.root/"objects"/(loc[0]+".sqlite"))==self.seen[loc[0]],
                    "Pack changed during use")
        stored=db.execute("select kind,data from block where hash=?",(h,)).fetchone()
        require(stored and stored[0]==kind,"Missing or wrong object")
        b=gzip.decompress(stored[1]) if kind=="cif" else stored[1]
        require(hashlib.sha256(b).hexdigest()==h,"Bad member hash")
        return b

    def get(self,sid,pid,q):
        require(file_key(self.index)==self.mark,"Catalog changed during use")
        found=self.catalog.execute("select trial,flags,record,source from selected where sid=? and pid=? and q=?",
                                   (sid,pid,q)).fetchone()
        require(found,"Unknown observation in this version")
        trial,flags,ref,stamp=found
        content=json.loads(self.read(ref,"observation"))
        require(content["identity"]==stamp,"Stale content")
        evidence={k:json.loads(zlib.decompress(self.read(v,"evidence"))) for k,v in content["evidence"].items()}
        r=evidence["source"]
        require((r["sid"],r["pid"],r["qualified_no"])==(sid,pid,q) and
                evidence["register"]["flags"]==flags and
                ("HA" in evidence)==(not flags&255) and r["structural_use"]=="STAGED_STRUCTURAL_ONLY",
                "Observation or scope mismatch")
        parts={role:self.read(h,"cif") for role,h in content["assets"].items()}
        require(set(parts)=={"holo","apo","ligand"},"Incomplete triplet")
        return dict(trial=trial,sid=sid,pid=pid,qualified_no=q,scope=r["structural_use"],
                    motion="limited" if flags&255 else "measured",flags=flags,
                    assets=content["assets"],evidence=evidence),parts
