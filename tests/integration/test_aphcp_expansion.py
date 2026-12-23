"""Synthetic controls for cross-ligand measurements and read access."""
import copy
from pathlib import Path
import tempfile
import unittest
from unittest.mock import Mock
import numpy as np

from aphcp_contrast import compare_holos, ligand_check, refine_context
from aphcp_expansion import Expansion
from aphcp_prescreen import screen_status, target_limits
from triplet_motion_math import Frame


class FourthRoundTests(unittest.TestCase):
    def setUp(self):
        grid = np.random.default_rng(1223).normal(size=(24, 3))
        self.lig = {"atoms": [[0, name, "", "C", i, 1.] for i, name in enumerate("ABC")],
                    "xyz": np.eye(3).tolist(), "has_alt": False,
                    "members": [{"identity": [None]*6+["AAA"]}]}
        self.a = dict(src=["s", 1, "1", "1.A", "1"], cid=2, seq=["GLY"]*24,
                      grid=grid, sid="a", pdb="A", code="ccd:A", identity="A"*20,
                      sites={i:("GLY", {}) for i in range(1,7)}, arm=Frame(np.eye(3), np.zeros(3)),
                      ligand=np.eye(3), construct=True, quality=2, chem_flags=[], context={},role="REVIEW")
        self.b = copy.deepcopy(self.a)
        self.b.update(sid="b", pdb="B", code="ccd:B", identity="B"*20)

    def test_rigid_transform(self):
        r = np.array([[0.,-1.,0.],[1.,0.,0.],[0.,0.,1.]])
        t = np.array([7.,2.,4.])
        f = Frame(r,t)
        self.b.update(grid=f.apply(self.b["grid"]), ligand=f.apply(self.b["ligand"]),
                      arm=f.inverse())
        x = compare_holos(self.a,self.b)
        self.assertTrue(x["clean"])
        self.assertLess(x["max_ca_A"], 1e-8)
        self.assertLess(x["projection_max_A"], 1e-8)

    def test_displacement_and_reverse(self):
        self.b["grid"][1,0] += 3.
        x = compare_holos(self.a,self.b)
        y = compare_holos(self.b,self.a)
        self.assertAlmostEqual(x["max_ca_A"], 3.)
        self.assertAlmostEqual(y["local_rms_A"], x["local_rms_A"])

    def test_wrong_copy_or_source(self):
        self.b["src"][3] = "2.A"
        with self.assertRaises(ValueError):
            compare_holos(self.a,self.b)
        self.b.update(src=self.a["src"],pdb="A")
        with self.assertRaises(ValueError):
            compare_holos(self.a,self.b)

    def test_wrong_pocket(self):
        self.b["sites"] = {i:("GLY",{}) for i in range(8,14)}
        with self.assertRaises(ValueError):
            compare_holos(self.a,self.b)

    def test_mask_not_count(self):
        del self.b["sites"][1]
        self.b["sites"][7] = ("GLY",{})
        self.a["grid"][0,0] += 100
        r = compare_holos(self.a,self.b)
        self.assertEqual(r["common"], [2,3,4,5,6])
        self.assertEqual(r["anchors"],17)
        self.assertLess(r["max_ca_A"], 1e-8)

    def test_unstable_support(self):
        self.b["grid"][9:] = np.nan
        r = compare_holos(self.a,self.b)
        self.assertFalse(r["clean"])
        self.assertNotIn("local_rms_A", r)

    def test_environment(self):
        self.b["context"]["metal_5.0"] = "changed"
        self.assertIn("environment", compare_holos(self.a,self.b)["limitations"])

    def test_missing(self):
        self.a["grid"][0] = np.nan
        self.assertIn("missing_pocket_ca", compare_holos(self.a,self.b)["limitations"])

    def test_symmetry_and_disorder(self):
        self.a["sites"][2] = ("VAL",{})
        self.b["sites"][2] = ("VAL",{})
        self.b["sites"][3] = ("GLY",None)
        x = compare_holos(self.a,self.b)
        self.assertFalse(x["clean"])
        self.assertFalse(x["chi1_deg"])

    def test_graph_and_frame(self):
        self.b["identity"] = self.a["identity"]
        self.b["arm"].t[0] += 2.
        r = compare_holos(self.a,self.b)
        self.assertIn("same_graph_or_stereo_only", r["limitations"])
        self.assertIn("frame_disagreement", r["limitations"])

    def test_limits(self):
        self.assertEqual(target_limits(self.lig), [])
        self.lig["has_alt"] = True
        self.lig["atoms"][0][-1] = .49
        self.assertEqual(len(target_limits(self.lig)),2)
        self.assertEqual(screen_status("clear",target_limits(self.lig)), "no_local_check")
        self.assertIsNone(screen_status(None,target_limits(self.lig)))
        self.assertEqual(screen_status("partial_pocket",target_limits(self.lig)), "partial_pocket")
        self.lig["has_alt"] = False
        self.lig["atoms"][0][-1] = .5
        self.assertFalse(target_limits(self.lig))
        self.lig["atoms"].pop()
        with self.assertRaises(ValueError):
            target_limits(self.lig)
        self.lig["xyz"].pop()
        self.assertIn("few_target_atoms", target_limits(self.lig))

    def test_chemistry(self):
        record = dict(chem="ccd:AAA",target=self.lig)
        self.assertIsNone(ligand_check(record,{})[0])
        record["chem"] = "ccd:BBB"
        with self.assertRaises(ValueError):
            ligand_check(record,{})

    def test_increment_protection(self):
        lib = Expansion.__new__(Expansion)
        lib.extra = Mock(version="four")
        lib.prior = Mock()
        lib.extra._locate.return_value = {"flags":8, "batch":"r400"}
        with self.assertRaises(ValueError):
            lib.get("four","s",1,0)
        with self.assertRaises(ValueError):
            lib.get("four","s",1,False)
        lib.resolve = Mock(return_value={"edition":4})
        with tempfile.TemporaryDirectory() as d:
            with self.assertRaises(ValueError):
                lib.request([("s",1,0)],Path(d)/"out")
            lib.prior.directory.request.assert_not_called()

    def test_compare_actual_holo_inventory(self):
        both = compare_holos(self.a, self.b)
        self.assertTrue(both["clean"])
        for value in ("conditional", "same_components_only", "inventory_difference", "unchecked"):
            limited = refine_context(both, value)
            self.assertFalse(limited["clean"])
            self.assertTrue(limited["pre_context_clean"])
            with self.assertRaises(ValueError):
                refine_context(limited, "neither_observed")
        self.assertTrue(refine_context(both, "neither_observed")["clean"])
        self.assertFalse(refine_context(dict(both, clean=False), "neither_observed")["clean"])

    def test_linked_residue_is_not_a_ligand_bond(self):
        dictionary = {"AAA": dict(inchi="X", atoms={k:["C",0,"N"] for k in "ABC"}, bonds=[])}
        chem = dict(components={"chem_comp_atom":[dict(atom_id=k, type_symbol="C")
                                                for k in "ABC"]},
                    links=[{"source":{"ends":[{"id":"12"},{"id":"17"}]}}], omitted=[])
        r = dict(target=self.lig,chem="ccd:AAA",chemistry=chem)
        self.assertEqual(ligand_check(r,dictionary), ("X", []))
        chem["links"][0]["source"]["ends"][1]["id"] = "1"
        self.assertIn("target_link", ligand_check(r,dictionary)[1])
