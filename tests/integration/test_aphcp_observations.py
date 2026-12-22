"""Cross-version lookups must never substitute one trial or another chain."""
import sqlite3
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from aphcp_observations import Observations, signature
from build_aphcp_increment import SCHEMA, validate
from triplet_volumes import file_key


class TestIncrement(unittest.TestCase):
    def setUp(self):
        self.a = ("s", 7, 0)
        self.b = ("s", 8, 1)
        self.pair = dict(sid="s",rows=[dict(key=x) for x in (self.a,self.b)],
                         edges=[dict(i=0,j=1,source=self.a,target=self.b)])
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.v = v = Observations.__new__(Observations)
        v.base,v.version,v.main = "one","two",None
        v.path = Path(tmp.name)/"index"
        v.db = sqlite3.connect(v.path)
        self.addCleanup(v.db.close)
        v.db.executescript(SCHEMA)
        for n,ver,p,q in [(0,"one",7,0),(1,"two",8,1)]:
            v.db.execute("""insert into observation values(?,?,'s',?,?,?,1,'arm',1,'l',
                          'REVIEW',256,'protect',0,'[]','[]','digest')""",(n,ver,p,q,n))
            for chain,label in (("1.A",1),("2.A",5)):
                v.db.execute("""insert into pocket values(?,'apo','a','1','h','1',1,?,?,'a','ALA')""",
                             (n,chain,label))
        v.db.commit()
        v.mark = file_key(v.path)

    def test_experiment_and_residue_bound_to_same_copy(self):
        self.assertEqual(self.v.search(pdb="a",copy="1.A",residue=1),[("two",*self.b)])
        self.assertEqual(self.v.search(copy="2.A",residue=1),[])
        self.assertEqual(self.v.search(assembly="2"),[])

    def test_hidden_parent(self):
        self.assertEqual(self.v.keys("s"),[("two",*self.b)])
        with self.assertRaisesRegex(ValueError,"Base unavailable"):
            self.v.get("one",*self.a)

    def test_wrong_identities(self):
        for bad in (("one",*self.b),("two",*self.a),("wrong",*self.b),
                    ("two","s",8,0),("two","other",8,1),("two","s",8,True)):
            with self.assertRaises(ValueError):
                self.v.get(*bad)

    def test_changed_index(self):
        with self.v.path.open("ab") as out:
            out.write(b"x")
        with self.assertRaisesRegex(ValueError,"Index replaced"):
            self.v.keys("s")

    def test_no_trial_only_relationship(self):
        validate(self.pair,[self.a,self.b])
        with self.assertRaises(ValueError):
            validate(self.pair,[self.b,self.a])

    def test_wrong_edge(self):
        self.pair["edges"][0]["source"]=self.b
        with self.assertRaises(ValueError):
            validate(self.pair,[self.a,self.b])

    def test_edge_coverage(self):
        for edges in ([],self.pair["edges"]*2):
            with self.assertRaises(ValueError):
                validate(dict(self.pair,edges=edges),[self.a,self.b])

    def test_restriction(self):
        src=dict(record_no=2,layer="ordinary")
        obs=dict(trial=1,sid="s",pid=7,qualified_no=0,flags=4,scope="structural",
                 motion="limited",assets={},evidence=dict(source=src))
        lab=dict(key=[1,*self.a],assignment={},record_no=2,flags=4,scope="structural",
                 motion="limited",assets={},restriction="limited")
        with patch("aphcp_observations.identity",return_value={}):
            signature(obs,lab,None)
            for extra in ["context","pocket","ca","chain_pairs","registration"]:
                with self.assertRaisesRegex(ValueError,"Restricted measurement"):
                    signature(obs,{**lab,extra:{}},None)
