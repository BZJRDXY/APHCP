"""Deterministic, source-free controls for the development panel reader and motion metrics."""
from pathlib import Path
import sys
import tempfile
import unittest
from types import SimpleNamespace

import numpy as np
from scipy.spatial.transform import Rotation

sys.path.insert(0, str(Path(__file__).resolve().parents[2]/"scripts"))
from triplet_sources import digest
from triplet_motion import frozen_panel, encode, domain_masks
from triplet_motion_math import (Frame, fit, rms, pair_changes, side_measure, circular,
                                 body_changes, torsion, angle)
from triplet_motion_compare import compare, equivalent, measure_residue, summarize_residues
from triplet_motion_atoms import Atom, common_atoms, variants, Neighborhood
from triplet_motion_space import boundary_reachable, RADII
from triplet_motion_state import check_image, site_keys, Position
from verify_triplet_motion import independent_rotation, audit_edge


SHAPE = np.array([[0,0,0],[2,0,0],[0,3,0],[0,0,4],[1,2,3]],float)
ROT = Frame(Rotation.from_euler("zyx",[130,10,45],degrees=True).as_matrix(),np.array([7.,-3.,5.]))
I = Frame(np.eye(3),np.zeros(3))


def state(key,ca):
    return SimpleNamespace(key=key,ca=ca,valid=np.isfinite(ca).all(axis=1),site={})


def layout():
    ids = np.array(["X"]*10)
    return SimpleNamespace(pocket=[5,6,7,8,9],mask=np.arange(10)>=5,chains=ids,
                           masks={"X":ids=="X"})


class Motion(unittest.TestCase):
    def test_region_validation(self):
        obj = SimpleNamespace(keys=range(20),regions={"A":(0,20)})
        spec = {"evidence":"synthetic","regions":{"N":[["A",1,9]],"C":[["A",10,20]]}}
        self.assertEqual(domain_masks(obj,spec)["C"].sum(),11)
        spec["regions"]["N"][0][2]=10
        with self.assertRaises(ValueError):
            domain_masks(obj,spec)

    def test_independent_frame_and_shared_error(self):
        x = np.vstack([SHAPE,SHAPE+12])
        y = ROT.apply(x)
        r = independent_rotation(x-x.mean(0),y-y.mean(0))
        np.testing.assert_allclose(r,ROT.r,atol=1e-8)
        valid = np.ones(len(x),bool)
        obj,_=compare(layout(),state("H",x),state("A",y),valid)
        def check(name,a,b,limit=1e-6):
            np.testing.assert_allclose(a,b,atol=limit)
        stats = {"frames":0}
        audit_edge(obj,x,y,valid,layout().mask,stats,check)
        obj["fits"]["core"]["translation"][1] += .01
        with self.assertRaises(AssertionError):
            audit_edge(obj,x,y,valid,layout().mask,stats,check)

    def test_radii_and_partial_coverage(self):
        import gemmi
        for e,r in RADII.items():
            self.assertEqual(round(gemmi.Element(e).vdw_r,2),r)
        statuses=["partial","no_sidechain","complete","nonstandard"]
        controls={k:dict(comparisons=[dict(backbone_complete=True,
                  backbone={},sidechain={"status":k})]) for k in statuses}
        counts=summarize_residues(controls)["coverage"]
        for tag in ("sidechain_partial","no_sidechain","complete_sidechain","unsupported_chemistry"):
            self.assertEqual(counts[tag],1)

    def test_periodic_image_and_no_duplicate(self):
        from scipy.spatial import cKDTree
        from collections import defaultdict
        obj=Neighborhood.__new__(Neighborhood)
        obj.crystal=True
        obj.basis=10*np.eye(3)
        obj.frac=np.eye(3)/10
        atom_xyz=np.array([[9.,1.,1.]])
        obj.model=SimpleNamespace(xyz=atom_xyz,tree=cKDTree(atom_xyz),atom_table=[("A",)])
        obj.images=[("x,y,z",I,atom_xyz[0]/10,atom_xyz[0]/10)]
        obj.copies=defaultdict(list,{"A":[I]})
        points=np.array([[1.,1.,1.],[9.,1.,1.]])
        hits=list(obj.lattice(points,2.1))
        self.assertEqual(len(hits),1)
        self.assertEqual(hits[0][0],0)
        self.assertAlmostEqual(hits[0][-1],2)
    def test_rigid_inverse_and_composition(self):
        t, record = fit(SHAPE,ROT.apply(SHAPE))
        self.assertLess(record["anchor_rmsd"],1e-9)
        np.testing.assert_allclose(t.inverse().apply(ROT.apply(SHAPE)),SHAPE,atol=1e-9)
        np.testing.assert_allclose(t.after(ROT).apply(SHAPE),ROT.apply(ROT.apply(SHAPE)),atol=1e-9)
        self.assertLess(np.linalg.norm(t.r.T @ t.r-np.eye(3)),1e-8)
        self.assertAlmostEqual(np.linalg.det(t.r),1)

    def test_reject_reflection(self):
        t, info = fit(SHAPE, SHAPE*[-1.,1.,1.])
        self.assertAlmostEqual(np.linalg.det(t.r),1)
        self.assertGreater(info["anchor_rmsd"],0.1)

    def test_both_ranks(self):
        line = np.zeros_like(SHAPE)
        line[:,0] = np.arange(5)
        for x,y in [(line,SHAPE),(SHAPE,line),(SHAPE[:2],SHAPE[:2])]:
            self.assertIsNone(fit(x,y)[0])
        self.assertEqual(fit(SHAPE[:3],SHAPE[:3])[1]["status"],"minimal_support")
        self.assertIsNone(rms(np.empty((0,3))))

    def test_displaced_pocket(self):
        x = np.vstack([SHAPE,SHAPE+12])
        y = x.copy()
        y[5:,0] += 5
        fixed = np.ones(len(x),bool)
        out,_ = compare(layout(),state("H",x),state("A",y),fixed)
        self.assertAlmostEqual(out["fits"]["core"]["pocket_rmsd"],5)
        self.assertAlmostEqual(out["fits"]["pocket"]["pocket_rmsd"],0)
        np.testing.assert_allclose(out["fits"]["core"]["pocket_shift"],[5,0,0],atol=1e-8)
        z = x.copy()
        z[5:,0] -= 5
        aa,_ = compare(layout(),state("A",y),state("B",z),fixed)
        self.assertAlmostEqual(aa["fixed"]["rmsd"],10)

    def test_structural_mask_fixed(self):
        x = np.vstack([SHAPE,SHAPE+12])
        y = x.copy()
        y[6] = np.nan
        obs = state("A",y)
        out,_ = compare(layout(),state("H",x),obs,obs.valid)
        self.assertEqual((out["expected_n"],out["pocket_n"]),(5,4))
        self.assertIn("partial_stable_ca",out["flags"])
        with self.assertRaises(ValueError):
            compare(layout(),state("H",x),obs,np.ones(len(x),bool))

    def test_hinge_and_interface(self):
        x = np.vstack([SHAPE,SHAPE+6])
        y = np.vstack([SHAPE,ROT.apply(SHAPE+6)])
        mask = np.arange(10)<5
        regions = {"a":mask,"b":~mask}
        z = body_changes(x,y,regions)
        self.assertAlmostEqual(z["relative"][0]["degrees"],angle(ROT.r))
        self.assertAlmostEqual(z["bodies"]["b"]["anchor_rmsd"],0)
        self.assertGreater(pair_changes(x,y,mask)["interface"]["max_abs"],1)

    def test_angular_wrap(self):
        self.assertEqual(circular(179,-179),2)
        self.assertEqual(circular(-179,179),-2)
        self.assertIsNone(torsion(SHAPE[0],SHAPE[1],SHAPE[1],SHAPE[3]))
        self.assertAlmostEqual(abs(torsion(SHAPE[1],SHAPE[0],SHAPE[2],SHAPE[3])),90)

    def test_coupled_ring(self):
        keys="N CA CB CG CD1 CD2 CE1 CE2 CZ".split()
        x=dict(zip(keys,np.random.default_rng(10).normal(size=(9,3))))
        y=dict(x,CD1=x["CD2"],CD2=x["CD1"],CE1=x["CE2"],CE2=x["CE1"])
        result=side_measure("PHE",x,y,I,True)
        self.assertEqual(result["permutation"],"coupled_ring")
        self.assertAlmostEqual(result["rmsd"],0)
        self.assertGreater(side_measure("PHE",x,y,I,False)["rmsd"],0)
        y["CE1"]=x["CE1"]
        self.assertGreater(side_measure("PHE",x,y,I,True)["rmsd"],0)

    def test_alt_never_fabricates_a_backbone(self):
        def trial(names):
            atoms = [Atom(k,"C",a,.5,SHAPE[i],i) for i,(k,a) in enumerate(zip(("N","CA","C","O"),names))]
            atoms += [Atom("O","O","",0.,SHAPE[0],8)]
            states = variants(atoms[::-1])
            self.assertFalse(common_atoms(states))
            p = Position("GLY",states,atoms,False,{k:(None,None) for k in states})
            return measure_residue(p,p,{"core":I})["comparisons"]
        for x in ("AABB","BBAA"):
            self.assertTrue(all(not r["backbone_complete"] for r in trial(x)))

    def test_shared_and_unknown(self):
        atoms=[Atom("CA","C","",1,SHAPE[0],1),Atom("CB","C","A",.5,SHAPE[1],2),
               Atom("CB","C","B",.5,SHAPE[2],3),Atom("C","C","?",1,SHAPE[3],4)]
        self.assertEqual(set(common_atoms(variants(atoms))),{"CA"})
        self.assertEqual(set(variants(atoms)),{"A","B"})

    def test_missing_side_chain(self):
        x={"CA":SHAPE[0],"CB":SHAPE[1],"N":SHAPE[2],"OG":SHAPE[3]}
        y={k:v for k,v in x.items() if k!="OG"}
        self.assertEqual(side_measure("SER",x,y,I,True)["status"],"partial")
        self.assertEqual(side_measure("SER",x,y,I,True)["chi_change"],[None])
        self.assertEqual(side_measure("GLY",x,x,I,True)["status"],"no_sidechain")
        self.assertEqual(side_measure("MSE",x,x,I,True)["status"],"nonstandard")

    def test_bad_chain_key(self):
        reg = dict(pairs=[{"holo":{"instance":"1.A"},"apo":{"instance":"2.A"}}],
                   mapped_site=[["1.A",1,"1","LYS","1.A",2,"2","LYS"]])
        with self.assertRaises(ValueError):
            site_keys(reg)

    def test_wrong_symmetry(self):
        base = state("X",SHAPE)
        remote = state("Y",ROT.apply(SHAPE))
        for obj,inst in [(base,"1.B"),(remote,"2.B")]:
            obj.pin="same"
            obj.lookup={1:1}
            obj.instances={"1.A":inst}
        probe=SimpleNamespace(pocket=[])
        action={"mapping":{"1.B":"2.B"}}
        self.assertLess(check_image(probe,base,remote,action,ROT)["max_A"],1e-8)
        with self.assertRaises(ValueError):
            check_image(probe,base,remote,action,I)
        with self.assertRaises(ValueError):
            check_image(probe,base,remote,{"mapping":{"1.B":"1.B"}},ROT)

    def test_provenance_and_tolerance(self):
        self.assertFalse(equivalent({"a":False},{"a":0}))
        self.assertFalse(equivalent({"a":["A"]},{"a":["B"]}))
        self.assertFalse(equivalent(None,0.0))
        self.assertTrue(equivalent(1.,1.+1e-9))
        with self.assertRaises(ValueError):
            encode({"m":float("nan")})

    def test_probe_channels(self):
        obj=Neighborhood.__new__(Neighborhood)
        obj.receptor={"1.A"}
        obj.crystal=True
        records = [("CA","C","Polymer"),("CG","C","Polymer"),("ZN","ZN","NonPolymer"),("X","C","Polymer")]
        obj.model = SimpleNamespace(atom_table=[
            ("A",1,"1","X",ent,Atom(k,e,"",1.,SHAPE[i],i)) for i,(k,e,ent) in enumerate(records)])
        obj.neighbors=lambda points,radius:iter([(0,"1.A",0,1.5,False),(0,"1.A",1,2.,False),
                                                 (0,"1.B",2,2.1,False),(0,"sym",3,2.51,True)])
        result=obj.probe(SHAPE,[[0]])["observations"]
        self.assertEqual(set(result),{"0/backbone","0/sidechain","0/metal","0/crystal_other_polymer"})
        self.assertEqual(result["0/crystal_other_polymer"]["contact_indices"],[])

    def test_grid_interior(self):
        grid=np.indices((3,3,3)).reshape(3,-1).T
        free=(grid==1).all(axis=1)
        self.assertEqual(boundary_reachable(grid,free),0)
        free[4]=True
        self.assertEqual(boundary_reachable(grid,free),2)

    def test_corrupt_panel(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d)
            root.joinpath("manifest.json").write_text('{"scope":"holdout","state":"PANEL_ONLY"}')
            with self.assertRaises(ValueError):
                frozen_panel(root,"stale","invalid")
            with self.assertRaises(ValueError):
                frozen_panel(root,digest(root/"manifest.json")[0],"invalid")
