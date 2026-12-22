"""Synthetic controls for exact snapshots and direct evidence."""
from pathlib import Path
import sqlite3
import tempfile
import unittest

from aphcp_catalog import Catalog, SCHEMA, check_edge
from aphcp_direct import direct
from triplet_volumes import file_key


class CatalogTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        c = self.c = Catalog.__new__(Catalog)
        c.path = Path(tmp.name)/"catalog.sqlite"
        c.base, c.version, c.parent = "base","new",None
        c.db = sqlite3.connect(c.path)
        c.db.row_factory = sqlite3.Row
        self.addCleanup(c.db.close)
        c.db.executescript(SCHEMA)
        import zlib
        site = zlib.compress(b'[[null,11,"1","ASP",null,12,"2","ASP"]]')
        for pid,batch in [(7,"b00"),(9,"r001"),(8,"pilot")]:
            c.db.execute("""insert into observation values
                (null,'s',?,0,?,1,2,'ordinary','REVIEW',0,'x','h','2',1,
                '[["1.A","2.A"]]',?,null,'r','sig',null,null,null,null)""",(pid,batch,site))
        c.db.commit()
        c.mark=file_key(c.path)

    def test_trial_collision_and_version(self):
        self.assertEqual(self.c.keys("s"),[("new","s",8,0),("new","s",9,0)])
        self.c.parent = Path(".")
        self.assertEqual(self.c.keys("s")[0],("base","s",7,0))
        for k in [("new","s",7,0),("new","s",9,1),("base","s",8,0),("new","xx",8,0)]:
            with self.assertRaises(ValueError):
                self.c.get(*k)

    def test_copy(self):
        self.assertEqual(len(self.c.search(copy="2.A",residue=12)),2)
        self.assertFalse(self.c.search(copy="1.A"))
        self.assertFalse(self.c.search(residue=11))

    def test_no_parent(self):
        with self.assertRaises(ValueError):
            self.c.get("base","s",7,0)

    def test_same_evidence(self):
        w=dict(supported=True,previous="measured_without_same_key",prior_key=True,direct="same_direction")
        edge=dict(left="7.0",right="8.0",sid="s",witness=[w],reg=[[],[]])
        with self.assertRaises(ValueError):
            check_edge("s",(7,0),(8,0),edge)
        w["prior_key"]=False
        check_edge("s",(7,0),(8,0),edge)
        with self.assertRaises(ValueError):
            check_edge("s",(8,0),(7,0),edge)

    def test_restricted(self):
        with self.assertRaisesRegex(ValueError,"Restricted"):
            direct(dict(motion="limited",flags=4),{},None,None)
