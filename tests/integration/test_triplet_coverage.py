"""Coverage is a lookup view. Trial 1 in one batch must not select trial 1 in another."""
from contextlib import closing
import sqlite3
import tempfile
import unittest
from pathlib import Path

from aphcp_coverage import SCHEMA, local, reconcile
from triplet_sources import digest


class TestLeads(unittest.TestCase):
    def setUp(self):
        tmp=tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root=Path(tmp.name).resolve()
        self.work=self.root/"work"
        with closing(sqlite3.connect(self.work)) as w:
            w.executescript("""
            create table site(sid,pid,q);
            insert into site values ('a',7,0),('b',8,2);
            create table tasks(sid,pid,qualified_no,hid,shard,flags,layer,role,record_no,lead);
            insert into tasks values ('a',7,0,1,0,256,'l','REVIEW',3,1),('b',8,2,2,1,4,'l','PASS',4,1),
                                     ('b',8,1,2,1,0,'l','PASS',3,0);
            """)
        self.db=sqlite3.connect(":memory:")
        self.addCleanup(self.db.close)
        self.db.executescript(SCHEMA)
        for n,(s,p,q,flags,role) in enumerate([("a",7,0,256,"REVIEW"),("b",8,2,4,"PASS")]):
            name=f"b{n}"
            self.db.execute("insert into batch values(?, 'p','f','h','a',1)",(name,))
            self.db.execute("""insert into lead values(?,?,?,?,?,?,?,1,?,'l',?,?,
                             'r','h','a','x','y','z','sig')""",(n+1,s,p,q,n+1,n,name,flags,role,n+3))
        self.db.commit()

    def verify(self):
        return reconcile(self.db,self.work,digest(self.work)[0])

    def test_trials_are_local(self):
        self.assertEqual(self.verify(),2)

    def test_wrong_copy_with_right_count(self):
        self.db.execute("update lead set qualified_no=1 where sid='b'")
        with self.assertRaisesRegex(ValueError,"Lead set"):
            self.verify()

    def test_limited_cannot_be_promoted(self):
        self.db.execute("update lead set flags=0 where sid='b'")
        with self.assertRaises(ValueError):
            self.verify()

    def test_wrong_record(self):
        self.db.execute("update lead set record_no=5 where sid='a'")
        with self.assertRaises(ValueError):
            self.verify()

    def test_incomplete(self):
        self.db.execute("delete from lead where sid='a'")
        with self.assertRaises(ValueError):
            self.verify()

    def test_bad_trial(self):
        self.db.execute("update lead set trial=2 where sid='a'")
        with self.assertRaisesRegex(ValueError,"Batch coverage"):
            self.verify()

    def test_no_path_escape(self):
        with self.assertRaises(ValueError):
            local(self.root,"..")

    def test_wrong_ledger(self):
        with self.assertRaises(ValueError):
            reconcile(self.db,self.work,"0"*64)
