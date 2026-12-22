"""Research panel provenance, exact parallelization and independent witness controls."""
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest

import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[2]/"scripts"))
from run_triplet_motion_panel import block_budget, panel, resume, verify_freeze
from triplet_motion import pair_groups
from triplet_sources import digest, dump
from triplet_project import fingerprint
from verify_triplet_effects import context_changes, reference_state, verify_witnesses, witnesses


class PanelTests(unittest.TestCase):
    def setUp(self):
        tmp=TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root=Path(tmp.name)

    def prepare(self):
        root=self.root
        ids=[f"site{i}" for i in range(140)]
        def lines(f,vals):
            (root/f).write_text("".join(t+"\n" for t in vals))
        lines("sites.ids",ids)
        lines("first8.ids",ids[:8])
        lines("remaining132.ids",ids[8:])
        lines("panel.jsonl",[json.dumps(dict(sid=s)) for s in ids])
        dump(root/"schema.json",dict(upstream={str(i):"abc" for i in range(8)}))
        for f,n in (("counts",140),("first8",8)):
            dump(root/(f+".json"),dict(n=n,qualified=n,basic=n,pass_register=n,edges=0,within=0,total_pairs=n))
        return self.reseal()

    def reseal(self):
        files={p.name:digest(p)[0] for p in self.root.iterdir() if p.name!="manifest.json"}
        manifest=self.root/"manifest.json"
        dump(manifest,dict(scope="development",state="PANEL_ONLY",files=files))
        return SimpleNamespace(panel=self.root,manifest_pin=digest(manifest)[0],subset="remaining132",
                               ids_pin=files["remaining132.ids"],freeze=None,freeze_pin=None)

    def test_ordered_complement(self):
        args=self.prepare()
        rows,_,n=panel(args)
        self.assertEqual((len(rows),rows[0]["sid"],n["qualified"]),(132,"site8",132))
        args.subset="first8"
        with self.assertRaises(ValueError):
            panel(args)

    def test_forged_overlap(self):
        self.prepare()
        path=self.root/"remaining132.ids"
        path.write_text(path.read_text().replace("site8\n","site7\n"))
        with self.assertRaisesRegex(ValueError,"partition"):
            panel(self.reseal())

    def test_modified_panel(self):
        args=self.prepare()
        (self.root/"panel.jsonl").write_text("invalid")
        with self.assertRaisesRegex(ValueError,"SHA"):
            panel(args)

    def test_holdout_refused_before_access(self):
        args=SimpleNamespace(panel=self.root/"absent",subset="holdout60",freeze=None,freeze_pin=None)
        with self.assertRaisesRegex(ValueError,"Freeze development"):
            panel(args)
        args.freeze=self.root/"freeze.json"
        dump(args.freeze,{"state":"unapproved"})
        args.freeze_pin=digest(args.freeze)[0]
        with self.assertRaisesRegex(ValueError,"configuration"):
            verify_freeze(args)

    def test_resumption(self):
        p=self.root/"site01.sqlite"
        cfg={"code":"one"}
        p.write_bytes(b"partial")
        self.assertIsNone(resume(p,"A",cfg))
        self.assertFalse(p.exists())
        self.assertEqual(len(list(self.root.glob("*.uncommitted.*"))),1)
        p.write_bytes(b"complete")
        receipt=dict(config=fingerprint(cfg),key="A",sha256=digest(p)[0])
        dump(p.with_suffix(".json"),receipt)
        self.assertEqual(resume(p,"A",cfg),receipt)
        for key,configuration in (("B",cfg),("A",{"code":"changed"})):
            with self.assertRaises(ValueError):
                resume(p,key,configuration)
        p.write_bytes(b"changed")
        with self.assertRaisesRegex(ValueError,"SHA"):
            resume(p,"A",cfg)

    def test_parallel_limits(self):
        inputs=[dict(edges=x) for x in [3,12345,4900,7500,13]]
        for limit in range(49):
            schedule=block_budget(inputs,limit,{5:98.})
            self.assertLessEqual(sum(schedule.values()),limit)
            self.assertTrue(all(2<=n<=8 for n in schedule.values()))
            self.assertNotIn(1,schedule)
        self.assertIn(5,block_budget(inputs,32,{5:98.}))

    def test_group_boundaries(self):
        groups=list(pair_groups([({"pid":n,"qualified_no":i},None,None)
                                 for n,i in ((1,0),(1,1),(2,0),(2,2))]))
        self.assertEqual([[r["pid"] for r,_,_ in g] for g in groups],[[1,1],[2,2]])


class EffectTests(unittest.TestCase):
    def residue(self, sign, alt=""):
        xyz={"N":[0,1,0],"CA":[0,0,0],"C":[-1,-1,0],"O":[-2,-1,0],
             "CB":[1,0,0],"OG":[1,0,sign*1.3]}
        raw=[[i,k,k[0],alt,1.,p] for i,(k,p) in enumerate(xyz.items())]
        state=dict(pocket={"8":dict(comp="SER",atoms=raw)})
        return reference_state(state,np.array([[[1,0,1.4]],[[1,0,1.5]]]))

    def test_direct_witness(self):
        x,y=self.residue(1.),self.residue(-1.)
        ref=witnesses(x,y)
        self.assertEqual(ref.keys(),{("8","OG")})
        self.assertAlmostEqual(ref["8","OG"][2],2.6)
        self.assertEqual(ref,witnesses(y,x))
        self.assertFalse(witnesses(x,x))
        self.assertFalse(witnesses(self.residue(1.,"A"),y))

    def test_forged_or_lost_witness(self):
        ref=witnesses(self.residue(1.),self.residue(-1.))
        guard=dict(side_evidence={},first_torsion_positions=[],decision="no_trigger",keep=[])
        with self.assertRaises(ValueError):
            verify_witnesses(ref,guard)
        guard["side_evidence"]={"8":{"first_torsion_witness":["OG"]}}
        with self.assertRaises(ValueError):
            verify_witnesses({},guard)

    def test_component_context(self):
        metal={"0/metal":("ZN","ZN")}
        self.assertEqual(context_changes(None,[{},{}]),{"context_unresolved"})
        self.assertFalse(context_changes([metal,metal],[metal,metal]))
        self.assertEqual(context_changes([metal,metal],[{},{}]),{"near_metal"})
        self.assertEqual(context_changes([metal,{}],[{},{}]),{"context_frame_dependent"})
