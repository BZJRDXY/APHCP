"""Tests for the portable structural snapshot, including limited cases."""
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sqlite3
import sys
from tempfile import TemporaryDirectory
import unittest

import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"scripts"))
from run_triplet_native import account, roster
from triplet_native import insert, member_links, SCHEMA, sources
from triplet_motion import encode
from triplet_native_read import get, open_snapshot
from triplet_project import fingerprint
from triplet_sources import digest, dump
from verify_triplet_native import opened


def atom(member,name,serial,alt=""):
    return [member,name,alt,name[0],serial,1.]


class NativePilot(unittest.TestCase):
    def setUp(self):
        temp=TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root=Path(temp.name)
        self.db=sqlite3.connect(":memory:")
        self.addCleanup(self.db.close)
        self.db.executescript(SCHEMA)
        self.item=dict(trial=1,sid="one",pid=23,qualified_no=3,role="REVIEW",layer="test",
                       arm="natural",chem="x",flags=2)
        self.source=dict(sid="one",pid=23,qualified_no=3,structural_use="STAGED_STRUCTURAL_ONLY")
        self.asset=[(sha256(x).hexdigest(),1,1,gzip.compress(x)) for x in (b"a",b"b",b"c")]
        self.evidence=dict(source=encode(self.source),register=encode({"flags":2}),
                           restriction=encode({"reason":"limited"}))

    def add(self):
        insert(self.db,(self.item,self.asset,self.evidence,(0.,)*6))

    def test_shared_and_ordinal(self):
        self.add()
        self.item.update(trial=2,pid=24)
        self.source.update(pid=24)
        self.evidence.update(source=encode(self.source))
        self.add()
        record,parts=get(self.db,"one",23,3)
        self.assertEqual(record["motion"],"limited")
        self.assertEqual(parts,dict(holo=b"a",apo=b"b",ligand=b"c"))
        self.assertEqual(self.db.execute("select count(*) from asset").fetchone()[0],3)
        for key in [("two",23,3),("one",23,0),("one",25,3)]:
            with self.assertRaises(ValueError):
                get(self.db,*key)

    def test_stale_record_and_corrupt_asset(self):
        self.add()
        self.db.execute("update sample set flags=0")
        with self.assertRaises(ValueError):
            get(self.db,"one",23,3)
        self.db.execute("update sample set flags=2")
        self.db.execute("update asset set payload=?",(gzip.compress(b"d"),))
        with self.assertRaises(ValueError):
            get(self.db,"one",23,3)

    def test_refuse_repeated_or_changed_input(self):
        p=self.root/"panel"
        p.write_text(json.dumps(self.item)+"\n"+json.dumps(dict(self.item,trial=2)))
        with self.assertRaisesRegex(ValueError,"Repeated"):
            roster(p,digest(p)[0])
        with self.assertRaisesRegex(ValueError,"SHA"):
            roster(p,"bad")

    def test_native_paths_and_worker_factories(self):
        for f in ("base","mapping.sqlite","chains.sqlite","pairs"):
            sqlite3.connect(self.root/f).close()
        a=self.root/"base"
        x=sources(a,self.root,self.root/"pairs")
        y=opened(a,a,self.root)
        for d in (*x,*y):
            self.assertEqual(d.execute("pragma query_only").fetchone()[0],1)
            d.close()
        sources.cache_clear()
        opened.cache_clear()

    def test_open_snapshot(self):
        cfg=dict(format="aphcp-native-1")
        self.db.execute("insert into metadata values('config',?)",(json.dumps(cfg),))
        self.add()
        record=account(self.db,[self.item])
        self.assertEqual(record["motion"],{"limited":1})
        self.db.commit()
        path=self.root/"pilot"
        out=sqlite3.connect(path)
        self.db.backup(out)
        out.close()
        seal=self.root/"seal.json"
        dump(seal,dict(sha256=digest(path)[0],config=fingerprint(cfg)))
        pin=digest(seal)[0]
        db=open_snapshot(path,seal,pin)
        db.close()
        with self.assertRaises(ValueError):
            open_snapshot(path,seal,"future")
        with path.open("ab") as fp:
            fp.write(b"damaged")
        with self.assertRaises(ValueError):
            open_snapshot(path,seal,pin)

    def test_member_links(self):
        t=dict(members=[dict(identity=["1.A"]),dict(identity=["1.A"])],
               atoms=[atom(0,"C",2),atom(1,"N",7)],xyz=np.array([[0.,0.,0.],[1.32,0.,0.]]))
        self.assertEqual(member_links(t,[],{2:5,7:6})["unreached"],[])
        self.assertEqual(member_links(t,[],{2:5,7:7})["unreached"],[1])
        t["atoms"][1][2]="B"
        self.assertEqual(member_links(t,[],{2:5,7:6})["unreached"],[1])
        link=dict(source=dict(id="l",kind="covale",ends=[dict(id="2"),dict(id="7")]))
        self.assertEqual(member_links(t,[link],{})["unreached"],[])
