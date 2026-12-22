"""Synthetic controls for the descriptive sidecar, no external data required."""
import hashlib
import json
from pathlib import Path
import sqlite3
import sys
import unittest
import zlib

import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'scripts'))
from run_triplet_science import SCHEMA, canonical, counts, read_annotation
from triplet_science import (FORMAT, SCOPE, blocked_fit, fit, frame, identity, interface,
                             links, residue_metrics)
from triplet_science_context import agreement, contrast, signature, volume_delta


def limited():
    keys=dict(sid='s',pid=17,qualified_no=3)
    def chain(instance):
        return dict(model=1,assembly='1',instance=instance,label=instance.split('.')[1],operator='4')
    pairs=[dict(holo=chain(f'{i}.A'),apo=chain(f'{i}.B')) for i in [1,2]]
    h=dict(binding_instances=[['1.A','A','4'],['2.A','A','4']],target_residue_instances=[['1.D']],
           assembly='1',model_scope=[1],source_sha256='h')
    site=[[f'{i}.A',7,'7','SER',f'{i}.B',3,'3','SER'] for i in (1,2)]
    obs=dict(assembly='1',model=1,instance='1.B',required_chain_assignment=[['1.A','1.B'],['2.A','2.B']])
    r=dict(keys,record_no=5,holo_sha='h',holo_identity=json.dumps(h),structural_use=SCOPE,
           observation=json.dumps(obs),mapped_site=json.dumps(site),
           correspondence='[["1.A","1.B"],["2.A","2.B"]]',apo_chains='["1.B","2.B"]',
           apo_model=1,apo_assembly='1')
    e=dict(register=dict(keys,record_no=5,flags=1,pairs=pairs,mapped_site=site),source=r,restriction=dict(flags=1),
           target=dict(members=[dict(identity=['1.D'])]),scope=dict(eligibility=SCOPE,
           direction='Holo_to_Apo',full_register=False))
    return dict(keys,scope=SCOPE,motion='limited',flags=1,evidence=e)


def hit(serial,comp='ZN',distance=2.2,alt='',occ=1.,image=False):
    return dict(kind='metal',comp=comp,name=comp,element=comp,A=distance,serial=serial,inst='1.Z',
                label='Z',seq=str(serial),pos=None,j=0,image=image,alt=alt,occ=occ)


class Science(unittest.TestCase):
    def setUp(self):
        self.x=np.random.default_rng(42).normal(size=(48,3))
        self.y=self.x@np.array([[0,1,0],[-1,0,0],[0,0,1]])+[3,-2,7]

    def block(self,x,y):
        return blocked_fit(x,y,np.arange(len(x)),np.array([[3.,0.,1.]]),fit(x,y)[0])

    def test_rigid(self):
        z=self.block(self.x,self.y)
        self.assertEqual(z['status'],'within_1A')
        self.assertLess(max(z['max_heldout_A'],z['max_target_A']),1e-10)

    def test_regional(self):
        self.y[:12,0]+=12
        z=self.block(self.x,self.y)
        self.assertEqual(z['status'],'sensitive')
        self.assertAlmostEqual(z['folds'][0]['heldout_A'],12)

    def test_missing_and_degenerate(self):
        self.assertEqual(self.block(self.x[:11],self.y[:11])['status'],'few_anchors')
        self.assertEqual(self.block(self.x,np.ones_like(self.y))['status'],'no_fit')
        self.x[12:]=0
        self.assertEqual(self.block(self.x,self.y)['status'],'incomplete')

    def test_improper(self):
        with self.assertRaises(ValueError):
            frame(dict(rotation=np.diag([-1,1,1]),translation=np.zeros(3)))

    def test_reverse_interface(self):
        x=np.array([[0,0,0],[7,0,0],[8,0,0],[10,0,0]],float)
        y=x[[0,3,2,1]]
        for a,b in [(x,y),(y,x)]:
            z=interface(a,b,np.array([0]),np.array([1,2,3]))
            self.assertEqual(z['counts'],dict(gained=1,lost=1,boundary=1))
            self.assertEqual(z['pairs'][0][-1],'lost' if a is x else 'gained')
        self.assertIsNone(interface(x,y,[],[1])['pairs'])

    def test_chain_swap(self):
        r=limited()
        self.assertEqual(identity(r)['2.A'],'2.B')
        a,b=r['evidence']['register']['pairs']
        a['apo'],b['apo']=b['apo'],a['apo']
        with self.assertRaises(ValueError): identity(r)

    def test_coordinated_copy_swap(self):
        r=limited()
        e=r['evidence']
        a,b=e['register']['pairs']
        a['apo'],b['apo']=b['apo'],a['apo']
        e['source']['correspondence']='[["1.A","2.B"],["2.A","1.B"]]'
        with self.assertRaisesRegex(ValueError,'Wrong source observation'): identity(r)

    def test_wrong_pocket_copy(self):
        r=limited()
        e=r['evidence']
        e['register']['mapped_site'][0][4]='2.B'
        with self.assertRaisesRegex(ValueError,'Wrong pocket register'): identity(r)
        e['source']['mapped_site']=json.dumps(e['register']['mapped_site'])
        with self.assertRaisesRegex(ValueError,'Unbound pocket residue'): identity(r)

    def test_binding_operator_and_missing_observation(self):
        r=limited()
        r['evidence']['register']['pairs'][0]['holo']['operator']='1'
        with self.assertRaisesRegex(ValueError,'Wrong Holo binding copy'): identity(r)
        r=limited()
        del r['evidence']['source']['observation']
        with self.assertRaisesRegex(ValueError,'Missing copy evidence'): identity(r)

    def test_restriction(self):
        for k in ['guard_HA','layout','metals','HA','placement']:
            r=limited()
            r['evidence'][k]={}
            with self.assertRaises(ValueError): identity(r)
        r=limited()
        r['qualified_no']=0
        with self.assertRaises(ValueError): identity(r)

    def test_target_connections(self):
        t=dict(members=[dict(identity=['1.D'],missing_in_dictionary_comparison=None) for _ in range(2)],
               atoms=[[0,'C','','C',1,1.],[1,'N','','N',2,1.]],xyz=[[0,0,0],[1.3,0,0]],has_alt=False)
        z=dict(members=[0,1],atoms=[0,1],distance_A=1.3)
        ev=dict(explicit=[],adjacent_CN=[z],unreached=[])
        e=dict(chemistry=dict(member_links=ev,links=[]),target=t)
        self.assertEqual(links(e)['dictionary_unassessed'],[0,1])
        t['members'][1]['identity']=['2.D']
        with self.assertRaises(ValueError): links(e)
        ev.update(explicit=[dict(z,id='one',kind='covale')],adjacent_CN=[])
        e['chemistry']['links']=[dict(source=dict(id='one',kind='covale',ends=[dict(id='1'),dict(id='2')]))]
        self.assertEqual(links(e)['links'][0]['kind'],'explicit')
        e['chemistry']['links'][0]['source']['ends'][1]['id']='3'
        with self.assertRaises(ValueError): links(e)

    def test_alternates_and_occupancy(self):
        state=dict(ca_ambiguous=0,pocket={'0':dict(comp='LEU',label_seq=1,atoms=[[1,'CD1','C','A',.3,[0,0,0]]])})
        opt=dict(source='A',target='A',backbone_complete=True,backbone={},phi_psi_delta=[None,None],
                 sidechain=dict(status='complete',chi_change=[20.,-50.]))
        ha=dict(fits={'global':{},'core':{}},local={'0':dict(comparisons=[opt,dict(opt,target='B')])})
        e=dict(HA=ha,layout=dict(pocket=[0]),holo_state=state,apo_state=state,
               guard_HA=dict(first_torsion_positions=[],side_evidence={'0':dict(status='conditional_atoms')}))
        ca,l=residue_metrics(e,self.x[:1],self.y[:1],np.array([True]))
        self.assertTrue({'alternate','low_occupancy','check_terminal_permutation'}<=set(l['0']['flags']))
        self.assertIsNone(ca['core_A'])
        self.assertEqual(len(l['0']['options']),2)
        self.assertFalse(l['0']['strict'])

    def compare(self,h,c,p):
        return contrast(dict(holo=h,core=c,pocket=p),'metal',5.,True)

    def test_not_just_closest(self):
        h=[hit(1)]
        c=[hit(2),hit(3,'FE',4.6)]
        self.assertEqual(self.compare(h,c,c),'different_profile')
        self.assertEqual(self.compare(h,h+[hit(2,image=True)],h),'same_profile')
        self.assertNotEqual(signature(c),signature(c[:1]))

    def test_refuse_frame_swap(self):
        self.assertEqual(self.compare([hit(1)],[hit(2)],[hit(3)]),'frame_dependent')
        self.assertEqual(self.compare([hit(1)],[hit(2)],[hit(2)]),'same_profile')
        self.assertEqual(self.compare([],[],None),'limited')

    def test_contact_boundaries(self):
        for h in (hit(1,distance=5.),hit(1,occ=.3),hit(1,alt='B')):
            self.assertEqual(self.compare([h],[],[]),'conditional')

    def test_footprint_not_volume(self):
        self.assertIsNone(volume_delta(dict(status='unknown')))
        self.assertEqual(agreement([[-1,-1],[-2,1],[-3,0]],0),'less_in_apo')
        self.assertEqual(agreement([[-1,-1],[-2,1],[-3,0]],1),'frame_dependent')
        self.assertEqual(agreement([[1,2]],0),'limited')

    def test_exact_key_only(self):
        db=sqlite3.connect(':memory:')
        self.addCleanup(db.close)
        db.executescript(SCHEMA)
        a=dict(key=[1,'s',17,3],format=FORMAT,motion='limited',flags=1,direction='Holo_to_Apo',scope=SCOPE,
               assets={},target=dict(n=1,links=[],unreached=[]),construct=[],restriction='limited')
        blob=canonical(a)
        db.execute('insert into annotation values (?,?,?,?,?,?,?,?)',(*a['key'],1,'limited',
                   hashlib.sha256(blob).hexdigest(),zlib.compress(blob)))
        self.assertEqual(read_annotation(db,'s',17,3),a)
        with self.assertRaises(ValueError): read_annotation(db,'s',17,0)
        db.execute('update annotation set trial=2')
        with self.assertRaises(ValueError): read_annotation(db,'s',17,3)
        with self.assertRaises(ValueError): counts(dict(a,context={}))


if __name__=='__main__': unittest.main()
