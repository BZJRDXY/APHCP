"""Independent synthetic controls for per-angle, per-member and contact evidence."""
import unittest
import numpy as np
from scipy.spatial.transform import Rotation
import test_triplet_motion_guard as fixture
from triplet_motion_guard import assess, rotamer, witness
from triplet_motion_compare import compare
from verify_triplet_effects import reference_state, verify_witnesses, witnesses
from types import SimpleNamespace


def local_reference(residue, pts):
    atoms = [[i,k,'C','',1.,xyz] for i,(k,xyz) in enumerate(residue.states[''].items())]
    return reference_state({'pocket':{'0':{'comp':residue.name,'atoms':atoms}}},pts)


def confirm(a,b,p,q,ev):
    ref=witnesses(local_reference(a,p),local_reference(b,q))
    guard=dict(side_evidence={'0':ev},first_torsion_positions=[0] if ev['first_torsion_witness'] else [],
               keep=[ev['status']],decision='protect')
    verify_witnesses(ref,guard)
    return sorted(k[1] for k in ref)


class TestScopedBoundary(unittest.TestCase):
    def test_chi2_boundary_independent_chi1(self):
        for angle in (60.,59.99,60.01,-60.):
            a,b,_=fixture.TestGuard().lys_pair(115.)
            x,y=a.states[''],b.states['']
            axis=y['CG']-y['CB']
            r=Rotation.from_rotvec(np.deg2rad(angle)*axis/np.linalg.norm(axis))
            for k in ('CD','CE','NZ'):
                y[k]=y['CB']+r.apply(y[k]-y['CB'])
            delta=x['CG']-y['CG']
            p=np.tile(x['CG']+3.2*delta/np.linalg.norm(delta),(2,1,1))
            for l,h in ((a,b),(b,a)):
                ev=rotamer(l,h,p,p)
                self.assertIn('CG',confirm(l,h,p,p,ev))
                self.assertEqual(bool(ev['boundary']),abs(angle)==60.)
                if abs(angle)==60.:
                    self.assertEqual(ev['boundary_chi_indices'],[2])

    def test_member_boundary_independent_whole(self):
        a,b=(fixture.residue([1.5,v,0]) for v in (1.4,-1.4))
        # Whole nearest 2.0 -> 3.6; second member 5.1 -> 3.6 is marginal.
        def points(r,ds):
            return np.tile([r.states['']['OG']+[d,0.,0.] for d in ds],(2,1,1))
        p,q=points(a,[2.,5.1]),points(b,[4.8,3.6])
        for l,h,s,t in ((a,b,p,q),(b,a,q,p)):
            ev=rotamer(l,h,s,t,groups={0:[0],1:[1]})
            self.assertEqual(confirm(l,h,s,t,ev),['OG'])
            self.assertIn('member:OG',ev['boundary'])
            self.assertTrue(ev['member_effects'][0]['effects'][0]['boundary'])
        ev=rotamer(a,b,p,points(b,[4.8,3.5]),groups={0:[0],1:[1]})
        self.assertFalse(ev['first_torsion_witness'])

    def test_subthreshold_overlap_only_warns(self):
        ca=np.random.default_rng(73).normal(size=(35,3))
        mask=np.arange(len(ca))<6
        lay=SimpleNamespace(pocket=list(range(6)),mask=mask,chains=np.array(['A']*len(ca)),masks={'A':mask|~mask})
        a,b=(fixture.state(k,ca) for k in ('H','a'))
        for s in (a,b):
            s.site={i:fixture.residue([1.5,1.4,0]) for i in lay.pocket}
        row,_=compare(lay,a,b,a.valid)
        pts=np.tile([[0.,0,0],[4.,0,0]],(2,1,1))
        for d,risk in ((1.75,True),(1.8,False),(2.,False)):
            hit=witness(pts,np.array([[0.,0,d]]),[['1.A',1,'1','SER','OG',3]])
            self.assertEqual(hit['status'],'below_witness')
            ev=assess(lay,a,b,row,dict(key='H',status='holo_target',projected=pts),
                      dict(key='a',projected=pts,**hit))
            self.assertEqual('single_atom_overlap' in ev['uncertain'],risk)
            self.assertNotIn('receptor_footprint_change',ev['keep'])
            self.assertEqual(ev['decision'],'unresolved' if risk else 'no_trigger')
