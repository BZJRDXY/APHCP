"""Negative controls for conservative, reversible geometry grouping."""
import copy
import gzip
import hashlib
import importlib.util
from pathlib import Path
import sqlite3
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[2]/"scripts"))
from triplet_groups import (SCHEMA, normalize, pose_distance, pose_key, project_edges,
                            receptor_edges)
from triplet_redundancy import file_hash, geometry_plan


def op():
    return dict(mapping={"1.A": "2.A", "2.A": "1.A", "1.L": "2.L", "2.L": "1.L"}, to="1",
                rotation=[[-1,0,0],[0,-1,0],[0,0,1]], translation=[10,0,0])


class GeometryTest(unittest.TestCase):
    def setUp(self):
        self.chains = {1:(10, "1", 1, ("1.A","2.A"))}
        self.assign = {1:(("1.H","1.A"),("2.H","2.A")), 2:(("1.H","2.A"),("2.H","1.A"))}
        self.ops = {(10,"1",1):[op()]}
        self.rows = [(23,0,1,1,11,None,2.,None,"complex"),
                     (23,1,1,2,12,None,2.,None,"complex")]

    def test_pair_permutation(self):
        edges, _, _ = project_edges(self.rows,self.chains,self.assign,self.ops,lambda _:0)
        self.assertEqual(edges,[(23,1,0,0,1)])

    def test_different_residue_or_annotation(self):
        edges, n, _ = project_edges(self.rows,self.chains,self.assign,self.ops,lambda k:k)
        self.assertEqual((edges,n),([],1))
        second = list(self.rows[1])
        second[5] = "CONFLICT"
        edges, _, n = project_edges([self.rows[0],second],self.chains,self.assign,self.ops,lambda _:0)
        self.assertEqual((edges,n),([],1))

    def test_no_operation_no_equivalence(self):
        self.assertFalse(project_edges(self.rows,self.chains,self.assign,{},lambda _:0)[0])

    def test_caller_keeps_own_record_and_map(self):
        import json
        import zlib
        c = sqlite3.connect(":memory:")
        db = sqlite3.connect(":memory:")
        db.executescript(SCHEMA)
        c.executescript("""
        create table relation(pid,qualified_no,cid,record_no,aid,mid);
        create table pair(pid,exp_id);
        create table chain_set(cid,assembly,model);
        insert into relation values(1,0,1,2,1,20),(1,1,1,4,2,21);
        insert into pair values(1,10);
        insert into chain_set values(1,'1',1);
        """)
        db.execute("insert into pair_geometry values(1,1,0,0,1)")
        db.execute("insert into action values(10,'1',1,0,'1',?)",
                   (zlib.compress(json.dumps(op()).encode()),))
        result = geometry_plan(c,db,1,1)
        self.assertEqual((result["base_no"],result["record_no"],result["map_id"]),(0,4,21))
        self.assertEqual(result["transform"]["mapping"]["1.A"],"2.A")
        self.assertIsNone(geometry_plan(c,db,1,0)["transform"])
        with self.assertRaises(ValueError):
            geometry_plan(c,db,1,2)
        db.execute("delete from action")
        with self.assertRaises(ValueError):
            geometry_plan(c,db,1,1)
        db.close()
        c.close()

    def test_normalized_mapping_keeps_auth_seq_insertion_and_chain(self):
        row = ["1.H",16,"15A","GLY","1.A",12,"11B","GLY"]
        for i in range(8):
            other = list(row)
            other[i] = "changed"
            self.assertEqual(normalize([row]) == normalize([other]), i == 4)

    def test_target_and_role(self):
        i = dict(assembly="1",model_scope=[1],altloc_scope="all",binding_instances=[["1.A","A","1"]],
                 target_residue_instances=[["1.L","L","1","2","X","2","LIG"]])
        row = [5,i,"ccd:LIG","REVIEW","ordinary",b""]
        other = copy.deepcopy(row)
        other[1]["binding_instances"][0][:3] = ["2.A","A","2"]
        other[1]["target_residue_instances"][0][:3] = ["2.L","L","2"]
        self.assertEqual(pose_key(row,op()),pose_key(other))
        other[3] = "PASS"
        self.assertNotEqual(pose_key(row,op()),pose_key(other))
        other[3] = "REVIEW"
        other[1]["target_residue_instances"][0][-2] = "3"
        self.assertNotEqual(pose_key(row,op()),pose_key(other))

    def test_target_coordinates_and_altloc(self):
        a = [dict(instance="1.L",component="LIG",author_chain="Y",author_seq="6",
                  observed_heavy_atoms=[dict(name="O",element="O",altloc="A",occupancy=.8,xyz=[1,2,3])])]
        b = copy.deepcopy(a)
        b[0]["instance"] = "2.L"
        atom = b[0]["observed_heavy_atoms"][0]
        atom["xyz"] = [9,-2,3]
        self.assertEqual(pose_distance(a,b,op()),0)
        atom["xyz"][0] += .005
        self.assertGreater(pose_distance(a,b,op()),.001)
        atom["altloc"] = "B"
        self.assertIsNone(pose_distance(a,b,op()))

    def test_receptor_preserves_entry_model_and_assembly(self):
        c = sqlite3.connect(":memory:")
        c.execute("create table chain_set(cid,eid,assembly,model,chains)")
        c.executemany("insert into chain_set values(?,?,?,?,?)",[
            (1,10,"1",1,'["1.A"]'), (2,10,"1",1,'["2.A"]'), (3,10,"2",1,'["2.A"]'),
            (4,11,"1",1,'["2.A"]'), (5,10,"1",2,'["2.A"]')])
        db = sqlite3.connect(":memory:")
        db.executescript(SCHEMA)
        receptor_edges(c,db,self.ops)
        self.assertEqual(db.execute("select * from receptor").fetchall(),[(2,1,0)])
        c.close()
        db.close()

    def test_wrapping_does_not_define_content(self):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / "sample.gz"
            payloads = []
            for stamp in (10,20):
                raw = gzip.compress(b"example",mtime=stamp)
                path.write_bytes(raw)
                payloads.append(file_hash((1,1,path,hashlib.sha256(raw).digest()))[-1])
            self.assertEqual(*payloads)
            with self.assertRaises(ValueError):
                file_hash((1,1,path,b"bad"))


@unittest.skipUnless(importlib.util.find_spec("gemmi") and importlib.util.find_spec("numpy"),
                     "Requires server crystallography environment")
class SymmetryTest(unittest.TestCase):
    def setUp(self):
        import numpy as np
        from triplet_symmetry import label_groups, whole_image
        self.matrix = np.diag([-1.,-1.,1.])
        self.rot = (self.matrix,np.zeros(3))
        self.inst = {"1.A":("A","1",(np.eye(3),np.zeros(3))),"2.A":("A","2",self.rot)}
        self.groups = label_groups
        self.make = whole_image

    def test_extra_water_prohibits_sharing(self):
        self.assertIsNotNone(self.make(self.groups(self.inst),self.rot,50))
        self.inst["1.W"] = ("W","1",self.inst["1.A"][-1])
        self.assertIsNone(self.make(self.groups(self.inst),self.rot,50))

    def test_no_reflection_or_duplicate_target(self):
        import numpy as np
        reflect = np.diag([1.,1.,-1.]),np.zeros(3)
        self.assertIsNone(self.make(self.groups(self.inst),reflect,50))
        self.inst["3.A"] = self.inst["2.A"]
        self.assertIsNone(self.make(self.groups(self.inst),self.rot,50))

    def test_strict_boundary(self):
        import numpy as np
        for v, holds in ((.0005,True),(.0009999999999976694,False),(.002,False)):
            self.inst["2.A"] = ("A","2",(self.matrix,np.array([v,0.,0.])))
            self.assertEqual(self.make(self.groups(self.inst),self.rot,50) is not None,holds)

    def test_assembly_symmetry_not_in_lattice(self):
        import gemmi
        from triplet_symmetry import lattice_operator
        s = gemmi.Structure()
        s.cell = gemmi.UnitCell(30,30,30,90,90,90)
        s.spacegroup_hm = "P 1"
        self.assertIsNone(lattice_operator(s,self.rot))
        s.spacegroup_hm = "P 1 1 2"
        self.assertIsNotNone(lattice_operator(s,self.rot))


if __name__=="__main__":
    unittest.main()
