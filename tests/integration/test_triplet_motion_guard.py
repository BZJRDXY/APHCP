"""Counterexamples to C-alpha-only comparisons and unsafe reduction."""
from pathlib import Path
import sys
import unittest
from copy import deepcopy
from types import SimpleNamespace

import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"scripts"))
from triplet_motion_guard import (assess, check_proposed_group, mask_sensitivity, measured_target,
                                  rotamer, support_pair, target_distance, witness)
from triplet_motion_compare import compare
from triplet_motion_state import Position
from verify_triplet_motion import verify_decision, verify_placement, verify_contacts


def residue(tip, comp="SER"):
    atoms = {"N":np.array([0.,1,0]), "CA":np.zeros(3), "C":np.array([0.,0,1.4]),
             "O":np.array([0.,1.,2]), "CB":np.array([1.5,0,0]), "OG":np.array(tip,float)}
    return Position(comp, {"":atoms}, [], True, {"":(None,None)})


def state(key,ca):
    return SimpleNamespace(key=key,ca=ca,valid=np.isfinite(ca).all(axis=1),site={})


def target(y):
    return np.tile([[[1.5,y,0.]]],(2,1,1))


class TestGuard(unittest.TestCase):
    def test_backbone_identical_flip(self):
        result=rotamer(residue([1.5,1.4,0]),residue([1.5,-1.4,0]),target(4),target(4))
        self.assertEqual(result["first_torsion_witness"],["OG"])
        self.assertEqual(result["status"],"target_facing_change")
        self.assertEqual(result["atoms"][0]["target_effect"]["direction"],"away")
        self.assertAlmostEqual(result["atoms"][0]["displacement"],2.8)

    def test_remote_rotation_is_not_a_gate(self):
        a,b=residue([1.5,1.4,0]),residue([1.5,-1.4,0])
        self.assertEqual(rotamer(a,b,target(9),target(9))["status"],"local_rotation")
        self.assertEqual(rotamer(a,b,None,None)["status"],"local_rotation")
        self.assertEqual(rotamer(a,a,target(4),target(4))["status"],"no_witness")

    def test_missing_or_alternatives(self):
        a,b=residue([1.5,1.4,0]),residue([1.5,-1.4,0])
        del b.states[""]["OG"]
        self.assertEqual(rotamer(a,b,None,None)["status"],"partial_side_or_backbone")
        b.states["A"]=a.states[""]
        self.assertEqual(rotamer(a,b,None,None)["status"],"conditional_atoms")

    def test_motion_of_reference_placement(self):
        x,y=np.array([1.5,1.4,0]),np.array([1.5,-1.4,0])
        w=target(4)
        w[0,0,1]=0
        self.assertIsNone(target_distance(x,y,w,w))

    def test_different_contacts_do_not_pool(self):
        atoms=np.array([[0.,0,0],[4.,0,0]])
        ids=[["1.A",1,"1","ALA","CB",i]for i in (1,2)]
        one=witness([atoms,atoms[::-1]],atoms,ids)
        self.assertEqual(one["status"],"below_witness")
        two=witness([atoms,atoms+.05],atoms,ids)
        self.assertEqual(two["status"],"repeated_overlap")
        ids[0]=ids[1]
        self.assertEqual(witness([atoms,atoms],atoms,ids)["status"],"below_witness")

    def test_two_disjoint_arms(self):
        x=np.random.default_rng(12).normal(size=(20,3))
        a,b=support_pair(x,x,np.arange(20),np.ones(20)*8,x[:3],False)
        self.assertIsNone(b)
        self.assertFalse(set(a[1][0]["indices"]) & set(a[1][1]["indices"]))
        y=x.copy()
        y[::2]+=3
        self.assertEqual(support_pair(x,y,np.arange(20),np.ones(20)*8,x[:3],False)[1],
                         "unstable_projection")

    def test_no_measured_target_when_ambiguous(self):
        s=SimpleNamespace(key="H")
        self.assertNotIn("projected",measured_target(s,dict(has_alt=True)))
        self.assertNotIn("projected",measured_target(s,dict(has_alt=False,atoms=[[.2]])))

    def test_guard_audit_will_not_drop_missing_data(self):
        guard=dict(scope="diagnostic_only",decision="no_trigger",uncertain=[],keep=[])
        with self.assertRaises(ValueError):
            verify_decision(guard,dict(flags=["partial_stable_ca"]))
        fake=dict(status="unresolved",reason="unknown",projected=[1,2,3])
        with self.assertRaises(ValueError):
            verify_placement(fake,None,None,None,None,None)

    def test_invisible_holo_position_can_change_global_fit(self):
        x=np.random.default_rng(7).normal(size=(20,3))
        y=x.copy()
        y[5,0]+=10
        h=x.copy()
        h[5]=np.nan
        m=mask_sensitivity(state("a",x),state("b",y),state("H",h))
        self.assertEqual(m["omitted"],[5])
        self.assertGreater(m["pair_A"],1)
        self.assertLess(m["triple_A"],1e-6)

    def test_minor_domain_can_move_despite_small_global_rmsd(self):
        x=np.random.default_rng(12).normal(size=(500,3))
        y=x.copy()
        y[:8]=x[:8] @ np.array([[0.,-1,0],[1,0,0],[0,0,1]])
        inds=np.arange(len(x))
        obj=SimpleNamespace(pocket=list(range(10,18)),mask=(inds>=10)&(inds<18),
                            chains=np.array(["A"]*500),masks={"A":inds>=0})
        a,b=state("a",x),state("b",y)
        row,_=compare(obj,a,b,a.valid,domains={"minor":inds<8,"core":inds>=8})
        risk=assess(obj,a,b,row,dict(key="a"),dict(key="b"))
        self.assertTrue(risk["ca_only"]["0.5"])
        self.assertIn("domain_motion",risk["keep"])

    def test_center_radius_is_not_pairwise_equivalence(self):
        clear={"decision":"no_trigger"}
        edges={("a","r"):(.9,1,clear),("b","r"):(.9,1,clear),("a","b"):(1.8,1,clear)}
        row=check_proposed_group(["b","r","a"],"r",edges,1.)
        self.assertTrue(row["center_covers"])
        self.assertEqual(row["blocked"],[("a","b")])
        self.assertEqual(row["endpoints"],("a","b"))
        for item in [(None,1,clear),(.5,1,{"decision":"protect"}),(.5,1,{"decision":"unresolved"})]:
            edges["a","b"]=item
            self.assertTrue(check_proposed_group(["b","r","a"],"r",edges,1.)["blocked"])
        edges["a","b"]=(.5,2,clear)
        self.assertFalse(check_proposed_group(["b","r","a"],"r",edges,1.)["consistent_mask"])

    def test_short_ser_rotation_is_retained_but_not_a_strict_positive(self):
        x=np.array([1.98,1.33,0.])
        theta=np.radians(80.)
        y=np.array([1.98,1.33*np.cos(theta),1.33*np.sin(theta)])
        projected=np.tile(x+3.2*(x-y)/np.linalg.norm(x-y),(2,1,1))
        for u,v in ((x,y),(y,x)):
            ans=rotamer(residue(u),residue(v),projected,projected)
            self.assertEqual(ans["status"],"short_target_effect")
            self.assertEqual(ans["short_target_effect"],["OG"])
            self.assertEqual(ans["first_torsion_witness"],[])
            self.assertAlmostEqual(abs(ans["chi_change"][0]),80.)
            self.assertLess(ans["distal"][0]["displacement"],2.)

    def lys_pair(self, degrees):
        x=dict(zip("N CA C O CB CG CD CE NZ".split(),
                   np.array([[-.52,1.35,0],[0,0,0],[-.55,-.77,1.19],[-.88,-.15,2.18],
                             [1.53,0,0],[2.1,-1.416,0],[3.63,-1.416,0],[4.2,-2.832,0],[5.69,-2.832,0]])))
        t=np.radians(degrees)
        c,s=np.cos(t),np.sin(t)
        rot=np.array([[1,0,0],[0,c,-s],[0,s,c]])
        y={k:rot@v if k in ("CG","CD","CE","NZ") else v for k,v in x.items()}
        u,v=x["NZ"],y["NZ"]
        pts=np.tile(u+3.2*(u-v)/np.linalg.norm(u-v),(2,1,1))
        a,b=[Position("LYS",{"":p},[],True,{}) for p in [x,y]]
        return a,b,pts

    def test_distance_change_below_both_rotamer_cutoffs(self):
        for deg in (35.,38.,41.):
            a,b,pts=self.lys_pair(deg)
            for left,right,direction in ((a,b,"away"),(b,a,"toward")):
                ev=rotamer(left,right,pts,pts)
                self.assertEqual(ev["status"],"projection_distance_only")
                self.assertFalse(ev["first_torsion_witness"] or ev["distal_target_effect"])
                nz=next(i for i in ev["distal"] if i["name"]=="NZ")
                self.assertAlmostEqual(nz["displacement"],5.664*np.sin(np.radians(deg/2)))
                self.assertEqual(nz["target_effect"]["direction"],direction)
                self.assertEqual(rotamer(left,right,pts+20,pts+20)["status"],"no_witness")
        a,b,pts=self.lys_pair(20.)
        self.assertEqual(rotamer(a,b,pts,pts)["status"],"no_witness")

    def test_moderate_angle_at_long_side_chain(self):
        a,b,pts=self.lys_pair(50.)
        for left,right in ((a,b),(b,a)):
            witness=rotamer(left,right,pts,pts)
            self.assertEqual(witness["status"],"distal_target_effect")
            self.assertIn("NZ",witness["distal_target_effect"])
            self.assertEqual(witness["first_torsion_witness"],[])
            self.assertAlmostEqual(abs(witness["chi_change"][0]),50.)
            self.assertEqual(rotamer(left,right,pts+20,pts+20)["status"],"no_witness")

    def test_member_transfer_hidden_by_whole_minimum(self):
        a,b,_=self.lys_pair(38.)
        x,y=[r.states[""]["NZ"] for r in (a,b)]
        u=(x-y)/np.linalg.norm(x-y)
        pts=np.array([x+3.2*u,y-3.2*u])
        for order in ([0,1],[1,0]):
            p=np.stack([pts[order]]*2)
            ev=rotamer(a,b,p,p,groups={order[0]:[0],order[1]:[1]})
            self.assertEqual(ev["status"],"member_distance_only")
            nz=next(r for r in ev["member_effects"] if r["atom"]=="NZ")
            self.assertEqual({r["member"]:r["direction"] for r in nz["effects"]},
                             {0:"away",1:"toward"})
            self.assertFalse(ev["first_torsion_witness"])
            self.assertEqual(rotamer(a,b,p+50,p+50,groups={0:[0],1:[1]})["status"],"no_witness")

    def test_roundoff_does_not_decide_thresholds(self):
        rng=np.random.default_rng(47)
        for deg,near in ((38.,4.),(60.,3.2)):
            for _ in range(50):
                a,b,_=self.lys_pair(deg)
                x,y=[r.states[""]["NZ"] for r in (a,b)]
                q,_=np.linalg.qr(rng.normal(size=(3,3)))
                offset=rng.normal(size=3)*100
                pts=np.tile((x+near*(x-y)/np.linalg.norm(x-y))@q+offset,(2,1,1))
                for rec in (a,b):
                    rec.states[""]={k:v@q+offset for k,v in rec.states[""].items()}
                ev=rotamer(a,b,pts,pts)
                self.assertEqual(ev["status"],"numeric_boundary")
                self.assertFalse(ev["first_torsion_witness"])

    def test_relative_motion_is_invariant_to_body_order_name_and_direction(self):
        p=np.vstack((2*np.eye(3),-2*np.eye(3)))
        theta=np.radians(8.)
        c,s=np.cos(theta),np.sin(theta)
        x=np.vstack((p+[30,0,0],p))
        y=np.vstack((p+[30,0,0],p@np.array([[c,s,0],[-s,c,0],[0,0,1]])))
        idx=np.arange(12)
        for reverse in (False,True):
            a,b=state("a",y if reverse else x),state("b",x if reverse else y)
            for first,second in (("A","B"),("Z","X")):
                pair=[(first,idx<6),(second,idx>=6)]
                for masks in (dict(pair),dict(pair[::-1])):
                    lay=SimpleNamespace(pocket=list(range(4)),mask=idx<4,
                                        chains=np.where(idx<6,first,second),masks=masks)
                    row,_=compare(lay,a,b,a.valid,domains=masks)
                    risk=assess(lay,a,b,row,dict(key="a"),dict(key="b"))
                    for k in ("chain_motion","domain_motion"):
                        rel=row[k]["relative"][0]
                        self.assertAlmostEqual(rel["max_centroid_shift"],60*np.sin(theta/2))
                        self.assertIn(k,risk["keep"])

    def test_placement_rejects_omitted_added_and_altered_atom_pairs(self):
        xyz=np.random.default_rng(23).normal(size=(18,3))
        points=np.array([[0.,0,0],[6.,0,0],[12.,0,0]])
        ids=[["1.A",i,str(i),"ALA","CB",11+i] for i in (1,2)]
        raw=points[:2]+.2
        (placements,arms,spread),_=support_pair(xyz,xyz,np.arange(18),np.full(18,9.),points,False)
        rec=witness(placements,raw,ids)
        rec.update(arms=arms,spread=spread,projected=placements)
        def check(name,x,y,limit=1e-6):
            if np.shape(x)!=np.shape(y) or not np.allclose(x,y,atol=limit,rtol=0):
                raise ValueError(name)
        def run(r):
            verify_placement(r,xyz,xyz,points,np.zeros(18,bool),check,(raw,ids))
        run(rec)
        for defect in ("target","serial","instance","distance","missing","duplicate","channel"):
            bad=deepcopy(rec)
            one=bad["contacts"][0]
            if defect=="target":
                one["target"]=20
            elif defect=="serial":
                one["receptor"][-1]=999
            elif defect=="instance":
                one["receptor"][0]="fake"
            elif defect=="distance":
                one["distances"]=[.2,.3]
            elif defect=="missing":
                bad.update(contacts=[],target_atoms=0,receptor_atoms=0,status="below_witness")
            elif defect=="duplicate":
                bad["contacts"].append(one)
            else:
                one["kind"]="backbone"
            with self.assertRaises(ValueError):
                run(bad)
