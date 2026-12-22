"""Volume publication, record identity and fault regressions using tiny fixtures."""
from contextlib import closing
import errno
import gzip
import hashlib
from pathlib import Path
import sqlite3
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"scripts"))
from triplet_motion import encode
from triplet_project import compact
from triplet_sources import dump,digest
from triplet_volumes import (CATALOG, Reader, commit_batch, new_file, object_path, publish)
from run_triplet_volumes import compute, costs, inherit, inspect, group_jobs, split_heavy


class VolumeTest(unittest.TestCase):
    def setUp(self):
        folder=tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.root=Path(folder.name)
        (self.root/"objects").mkdir()
        self.items=[dict(pid=i,qualified_no=1,sid="one",arm="A",layer="test",role="REVIEW",
                         chem="x",apo="apo",pdb="holo",flags=2,cid=4,trial=i) for i in (1,2)]

    def make(self,x):
        blob=lambda a:(hashlib.sha256(a).hexdigest(),len(a),1,gzip.compress(a))
        data=dict(source=encode(dict(sid=x["sid"],pid=x["pid"],qualified_no=1,
                                    structural_use="STAGED_STRUCTURAL_ONLY")),
                  register=encode(dict(flags=x["flags"])))
        return x,[blob(a) for a in (b"h",b"a",b"l")],data,None

    def release(self,name,items,parent=None):
        temp=new_file(self.root)
        with closing(sqlite3.connect(temp)) as db:
            db.executescript(CATALOG)
            db.execute("insert into config values(1,?)",(compact({"name":name}),))
            table=inherit(db,parent,items)
            records=[self.make(x) for x in items if (x["pid"],1) not in table]
            commit_batch(self.root,db,0,items,records,table,{})
            inspect(db,items,self.root)
        pin=publish(temp,self.root)
        manifest=self.root/(name+".json")
        dump(manifest,dict(status="NATIVE_VOLUMES_1",index=pin,parameters=dict(name=name)))
        return Reader(self.root,manifest,digest(manifest)[0])

    def test_old_and_new_keys(self):
        with closing(self.release("old",self.items)) as old:
            with closing(self.release("new",[dict(self.items[1],trial=1)],old)) as new:
                self.assertEqual(new.get("one",2,1)[0]["trial"],1)
                self.assertEqual(old.get("one",2,1)[0]["trial"],2)
                with self.assertRaises(ValueError):
                    new.get("one",1,1)
                self.assertEqual(old.get("one",1,1)[1]["apo"],b"a")
                with self.assertRaises(ValueError):
                    new.get("one",2,0)

    def test_incompatible_metadata(self):
        with closing(self.release("old",self.items))as old:
            for change in [dict(role="PASS"),dict(flags=0),dict(cid=5),dict(sid="two")]:
                with self.assertRaises(ValueError):
                    self.release("changed",[dict(self.items[0],**change)],old)

    def test_pack_damage_detected(self):
        with closing(self.release("old",self.items)) as old:
            p=object_path(self.root,old.catalog.execute("select pack from location limit 1").fetchone()[0])
            p.chmod(0o600)
            with p.open("ab") as stream:
                stream.write(b"damage")
            with self.assertRaisesRegex(ValueError,"SHA"):
                old.get("one",1,1)

    def test_dangling_pack_fails(self):
        with closing(self.release("old",self.items)) as old:
            p=object_path(self.root,old.catalog.execute("select pack from location limit 1").fetchone()[0])
            p.rename(self.root/"quarantined")
            with self.assertRaises(FileNotFoundError):
                old.get("one",1,1)

    def test_modified_after_first_read(self):
        with closing(self.release("old",self.items)) as old:
            old.get("one",1,1)
            p=object_path(self.root,old.catalog.execute("select pack from location limit 1").fetchone()[0])
            p.chmod(0o600)
            with p.open("ab") as stream:
                stream.write(b"altered")
            with self.assertRaisesRegex(ValueError,"Pack changed"):
                old.get("one",1,1)

    def test_restricted_lead_is_only_exported_once(self):
        from triplet_work_select import select
        with closing(sqlite3.connect(":memory:")) as db:
            db.row_factory=sqlite3.Row
            db.executescript("""
                attach ':memory:' as src;
                create table src.experiment(eid,pdb);
                insert into src.experiment values(1,'a'),(2,'b');
                create table src.pair(pid,exp_id);
                insert into src.pair values(1,2);
                create table src.holo(hid,exp_id);
                insert into src.holo values(1,1);
                create table tasks(hid,pid,qualified_no,shard,lead,mode);
                insert into tasks values(1,1,0,0,1,'restricted'),(1,1,1,0,0,'restricted');
            """)
            keys=[r["qualified_no"] for mode in ("lead","remaining","image","restricted")
                  for r in select(db,0,mode)]
            self.assertEqual(keys,[0,1])

    def test_partial_commit_not_visible(self):
        with closing(sqlite3.connect(":memory:")) as db:
            db.executescript(CATALOG)
            with self.assertRaises(ValueError):
                commit_batch(self.root,db,0,self.items,[self.make(self.items[0])],{},{})
            self.assertEqual(db.execute("select count(*) from selected").fetchone()[0],0)
            self.assertFalse(list(self.root.glob("*.json")))

    def test_work_groups(self):
        self.assertEqual(list(group_jobs(self.items,1)),[[x] for x in self.items])
        self.assertEqual(list(group_jobs(self.items,4)),[self.items])
        self.assertEqual(list(split_heavy([self.items],{1:11,2:1},10)),[[x] for x in self.items])
        self.assertEqual(list(split_heavy([self.items],{1:9,2:1},10)),[self.items])

    def test_compression_pinned_and_forwarded(self):
        from types import SimpleNamespace
        from run_triplet_volumes import engine
        from triplet_native import BatchCache
        args=SimpleNamespace(pin_sha="inputs")
        original=engine(args)
        self.assertEqual(original["gzip_level"],3)
        args.gzip_level=6
        self.assertNotEqual(original,engine(args))
        with patch("triplet_native.compact_structure") as write:
            model=SimpleNamespace(pin="x",pdb="p",model=1)
            BatchCache(gzip_level=6).component(model,1,["A"],"apo")
            self.assertEqual(write.call_args.kwargs["gzip_level"],6)
        with self.assertRaises(ValueError):
            BatchCache(gzip_level=2)

    def test_transient_only(self):
        with patch("run_triplet_volumes.create_record",
                   side_effect=[OSError(errno.ESTALE,"delayed"),"ok",ValueError("wrong identity")]) as p:
            rows,issues,counts=compute((self.items,None,None,None))
            self.assertEqual(p.call_count,3)
            self.assertEqual(rows,["ok"])
            self.assertEqual(counts["retried"],1)
            self.assertEqual(issues[0][0],2)

    def test_cost_is_new_work_only(self):
        a,b,c,_=self.make(self.items[0])
        self.assertFalse(costs([]))
        result=costs([(a,b,c,(1,2,3,4,10,.75))])
        self.assertEqual(result["cpu_worker_us"],750000)
        self.assertEqual(result["elapsed_worker_us"],10000000)
        self.assertEqual(result["component_bytes_before_sharing"],sum(len(x[-1]) for x in b))

    def test_path(self):
        with self.assertRaises(ValueError):
            object_path(self.root,"../unsafe")
