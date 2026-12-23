"""Small synthetic controls for immutable editions, restrictions and on-demand keys."""
from contextlib import closing
import json
from pathlib import Path
import sqlite3
import tempfile
import unittest
from unittest.mock import Mock
import zlib

from aphcp_collection import Collection, Directory
from triplet_sources import digest
from triplet_volumes import file_key


class DirectoryTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        path = self.root / "directory.sqlite"
        with closing(sqlite3.connect(path)) as c:
            c.executescript("""
              create table tasks(sid,pid,qualified_no,hid,flags,cid,aid,mid,record_no,role);
              insert into tasks values ('site',1,0,7,0,1,1,2,7,'REVIEW'),
                ('site',2,1,7,0,1,1,2,8,'REVIEW'), ('site',2,0,7,8,1,1,2,9,'REVIEW');
              create table site(hid,sid);
              insert into site values (7,'site');
              create view work as select pid,qualified_no q,hid,flags,record_no from tasks;
              create table issued(pid,q,edition,batch,trial);
              insert into issued values(1,0,1,'b00',1),(2,1,3,'r101',1);
              create table pair(pid,hid,eid,receipt);
              insert into pair values(1,7,11,'a'),(2,7,12,'b');
              create table experiment(eid,pdb,revision,sha);
              insert into experiment values(10,'X',1,'f'),(11,'Y',1,'g'),(12,'Z',2,'h');
              create table target(hid,eid,member_sha);
              insert into target values (7,10,'c');
              create table copies(cid,assembly,model,chains);
              insert into copies values (1,2,1,'["a"]');
              create table mapping(aid,correspondence);
              insert into mapping values (1,'[["s","a"]]');
              create table pocket(mid,residues);
              create table contrast(sid,p,q,j,k,ab,ba);
            """)
            c.execute("insert into pocket values (2,?)", (zlib.compress(b"[[8]]"),))
            c.commit()
        self.d = Directory(path, digest(path)[0])
        self.addCleanup(self.d.close)

    def test_wrong_pin(self):
        with self.assertRaises(ValueError):
            Directory(self.d.path, "0" * 64)

    def test_directory(self):
        self.assertEqual([v["edition"] for v in self.d.candidates("site")], [1, None, 3])
        self.assertEqual(len(self.d.candidates("site", 2)), 2)
        x = self.d.resolve("site", 2, 0)
        self.assertEqual((x["flags"], x["role"], x["mapped_site"]), (8, "REVIEW", [[8]]))
        for k in [("other", 1, 0), ("site", 1, False), ("site", 2, 2), ("site", True, 0)]:
            with self.assertRaises(ValueError):
                self.d.resolve(*k)

    def test_request(self):
        path = self.root / "out"
        k = ("site", 2, 0)
        for keys in [[], [k, k], [k, ("site", 2, 1)], [k, ("other", 1, 0)]]:
            with self.assertRaises(ValueError):
                self.d.request(keys, path)
            self.assertFalse(path.exists())
        self.assertEqual(self.d.request([k], path), digest(path)[0])
        row = json.loads(path.read_bytes())
        self.assertEqual((row["directory"], row["trial"], row["flags"]), (self.d.pin, 1, 8))
        with self.assertRaises(FileExistsError):
            self.d.request([k], path)

    def collection(self):
        c = Collection.__new__(Collection)
        c.directory = self.d
        c.versions = ("first", "second", "third")
        c.old = Mock(version="second")
        c.new = Mock(version="third")
        c.old.get.return_value = 1
        c.new.get.return_value = 3
        c.old._locate.return_value = dict(batch="b00",trial=1,flags=0,record_no=7)
        c.new._locate.return_value = dict(batch="r101",trial=1,flags=0,record_no=8)
        return c

    def test_editions(self):
        c = self.collection()
        first, third = ("first","site",1,0), ("third","site",2,1)
        self.assertEqual(c.batch([third, first, third]), [3, 1, 3])
        for key in [("first","site",2,1), ("third","other",2,1), ("third","site",2,0)]:
            with self.assertRaises(ValueError):
                c.get(*key)
        c.new._locate.return_value["flags"] = 8
        with self.assertRaises(ValueError):
            c.get(*third)

    def test_missing_contrasts(self):
        c = self.collection()
        c.edges = self.d.db
        c.path = self.d.path
        c.mark = file_key(c.path)
        self.assertEqual(list(c.contrasts("site")), [])
        c.mark = None
        with self.assertRaises(ValueError):
            list(c.contrasts("site"))

    def test_changed_directory(self):
        self.d.mark = None
        with self.assertRaises(ValueError):
            self.d.candidates("site")

    def test_restricted_feature_guard(self):
        c = self.collection()
        c.topics_path = self.d.path
        c.topics_mark = file_key(self.d.path)
        c.topics = Mock()
        c.topics.execute.return_value.fetchone.return_value = None
        with self.assertRaises(ValueError):
            c.features("first", "site", 1, 0)
        c._owner = Mock(return_value=(c.old, "b00"))
        c.old._locate.return_value["flags"] = 8
        self.assertIsNone(c.features("first", "site", 1, 0))
        c.topics.execute.return_value.fetchone.return_value = {"edition": 1}
        with self.assertRaises(ValueError):
            c.features("first", "site", 1, 0)
        c.topics_mark = None
        with self.assertRaises(ValueError):
            list(c.siblings("site"))
