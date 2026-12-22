"""Synthetic protections for post-pilot evidence and interrupted science output."""
import sys
import sqlite3
import unittest
from contextlib import closing
from pathlib import Path
from types import SimpleNamespace as NS
from unittest.mock import patch

import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"scripts"))
from triplet_peptide import adjacencies
from triplet_witness import adjudicate, comparable_atom
from triplet_motion_compare import packed,add_fixed
from triplet_reuse import label_status,reusable
from run_triplet_science import SCHEMA,ADDITIONAL,batch_hash,validate_batches


def guard(pos=1,direction="toward",atom="OG"):
    item=dict(first_torsion_witness=[atom],atoms=[dict(name=atom,target_effect=dict(direction=direction))])
    return dict(side_evidence={str(pos):item},first_torsion_positions=[pos],uncertain=["other_position"])


class Witness(unittest.TestCase):
    def run_case(self,edge,state='observed',frame=True,rev=False):
        return adjudicate((1,'OG','toward'),guard(5),edge,state,'observed',frame,rev)

    def test_wrong_residue_or_atom(self):
        self.assertFalse(self.run_case(guard(4))['supported'])
        self.assertFalse(self.run_case(guard(atom='CG'))['supported'])

    def test_conventions(self):
        self.assertTrue(self.run_case(guard())['supported'])
        self.assertFalse(self.run_case(guard(direction='away'))['supported'])
        self.assertTrue(self.run_case(guard(direction='away'),rev=True)['supported'])
        self.assertEqual(self.run_case(guard(),frame=False)['direct'],'frame_unknown')

    def test_existing_key_is_not_new(self):
        prior=guard()
        prior['side_evidence']['1']['status']='target_facing_change'
        for key,edge,rev in [((1,'OG','toward'),guard(),False),
                             ([1,'OG','toward'],guard(direction='away'),True)]:
            v=adjudicate(key,prior,edge,'observed','observed',True,rev)
            self.assertEqual(v['direct'],'same_direction')
            self.assertFalse(v['supported'])
            self.assertEqual(v['previous'],'already_observed')

    def test_novelty_requires_the_exact_prior_key(self):
        for prior in (guard(direction='away'),guard(atom='CG'),guard(2)):
            v=adjudicate((1,'OG','toward'),prior,guard(),'observed','observed',True)
            self.assertTrue(v['supported'])

    def test_bad_direction_cannot_be_reversed_into_evidence(self):
        with self.assertRaises(ValueError):
            adjudicate((1,'OG','away'),guard(5),guard(direction='unknown'),
                       'observed','observed',True,True)
        with self.assertRaises(ValueError):
            adjudicate(('1','OG','toward'),guard(),guard(),'observed','observed',True)

    def test_prior_uncertainty_is_not_absence(self):
        prior=guard(atom='CG')
        prior['side_evidence']['1']['boundary']=['OG']
        v=adjudicate((1,'OG','toward'),prior,guard(),'observed','observed',True)
        self.assertEqual(v['previous'],'uncertain')
        self.assertFalse(v['supported'])

    def test_equivalence(self):
        self.assertEqual(comparable_atom(NS(name='ASP'),'OD2'),'symmetric')
        self.assertEqual(comparable_atom(None,'CZ'),'not_visible')
        for cond in ('symmetric','not_visible','conditional'):
            self.assertFalse(self.run_case(guard(),cond)['supported'])


class Mask(unittest.TestCase):
    def fixed(self,mask):
        x=np.array([[0.,0,0],[1,0,0],[0,1,0],[1,1,0],[2,0,0],[3,0,0]])
        y=x.copy()
        y[-1,2]+=8
        v=np.ones(6,dtype=bool)
        layout=NS(mask=np.arange(6)>3,masks={'x':v})
        row=dict(fits={},flags=[])
        add_fixed(layout,NS(valid=v,ca=x),NS(valid=v,ca=y),mask,row)
        return row

    def test_excluded_extreme(self):
        q=self.fixed(np.arange(6)<5)
        self.assertAlmostEqual(q['fixed']['pocket_max'],0.)
        self.assertAlmostEqual(q['fits']['fixed_core']['pocket_max'],8.)
        self.assertNotEqual(q['fixed']['mask'],q['fits']['fixed_core']['score_mask'])
        self.assertNotEqual(packed(np.arange(6)<5),packed(np.arange(6)>0))

    def test_support(self):
        q=self.fixed(np.arange(6)>2)
        self.assertIn('fixed_core_limited',q['flags'])
        self.assertIsNone(q['fixed']['pocket_max'])


class Conditional(unittest.TestCase):
    def setUp(self):
        self.expected=[('B',2,'ARG',1),('B',1,'TRP',0)]
        self.c=(0,'C','A',4,.5,(0.,0,0))
        self.n=(1,'N','A',7,.5,(1.33,0,0))

    def test_empty_and_shared(self):
        shared=(*self.c[:2],'',*self.c[3:])
        self.assertEqual(adjacencies(self.expected,[shared,self.n])[0]['status'],'conditional')
        self.assertEqual(adjacencies(self.expected,[self.n])[0]['status'],'incomplete')
        self.assertEqual(adjacencies(self.expected,[])[0]['status'],'incomplete')
        self.assertEqual(adjacencies([('B',1,'TRP',0),('C',2,'ARG',1)],[self.c,self.n]),[])

    def test_prohibit_cross(self):
        c2=(0,'C','B',8,.5,(0,0,1))
        n2=(1,'N','B',9,.5,(1.33,0,1))
        v=adjacencies(self.expected,[self.c,self.n,c2,n2])[0]
        self.assertEqual([a['serial']for a in v['options']],[[4,7],[8,9]])
        self.assertEqual(adjacencies(self.expected,[self.c,n2])[0]['status'],'incomplete')
        self.assertEqual(adjacencies(self.expected,[self.c,self.c,self.n])[0]['status'],'incomplete')
        self.assertEqual(adjacencies([*self.expected,('B',2,'AA',5)],[])[0]['status'],'ambiguous_member')


class Storage(unittest.TestCase):
    def test_atomic_batch(self):
        with closing(sqlite3.connect(':memory:'))as db:
            db.executescript(SCHEMA+ADDITIONAL)
            row=(1,'s',1,0,0,'measured','pin',b'data')
            with self.assertRaises(RuntimeError):
                with db:
                    db.execute('insert into annotation values(?,?,?,?,?,?,?,?)',row)
                    raise RuntimeError('crash')
            self.assertEqual(validate_batches(db,[row[:6]],1),0)
            with db:
                db.execute('insert into annotation values(?,?,?,?,?,?,?,?)',row)
                db.execute('insert into batches values(0,1,?,1)',(batch_hash([(row,None)]),))
            self.assertEqual(validate_batches(db,[row[:6]],1),1)
            db.execute('update annotation set payload=?',(b'bad',))
            with self.assertRaises(ValueError): validate_batches(db,[row[:6]],1)

    def test_foreign_scope(self):
        with self.assertRaises(ValueError): reusable({}, {}, {}, 'old','new')
        record=dict(sid='s',pid=2,qualified_no=1,scope='a',assets={},evidence={'source':{'record_no':7}},flags=2,motion='limited')
        label=dict(key=[42,'s',2,1],scope='a',record_no=7,assets={},flags=2,motion='limited',direction='Holo_to_Apo')
        cfg=dict(native_sha='db',scope='a',context=True,code={'a':'v1'})
        self.assertEqual(label_status(record,label,cfg,'db',{'a':'v2'}),'recompute')
        with self.assertRaises(ValueError): label_status(record,label,cfg,'new',cfg['code'])
        with self.assertRaises(ValueError): label_status(record,dict(label,flags=0),cfg,'db',cfg['code'])
