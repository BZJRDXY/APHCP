"""Regression coverage for optional post-review policy, spatial broad phase and resume."""
from pathlib import Path
import sys
import unittest
from types import SimpleNamespace

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))

from apo_mixed_review import assembly_neighbors
from apo_c_use_decisions import ambiguous_preparation
from apo_supplemental_review import AdditionalReview


class TestNextRun(unittest.TestCase):
    def test_steps_and_token_boundaries(self):
        def check(raw):
            return ambiguous_preparation({"growth_details": [raw]}, [["NAD"]])

        self.assertTrue(check("NAD present, then soaked without NAD"))
        self.assertTrue(check("in the presence and absence of NAD"))
        self.assertTrue(check("without NAD, supplemented with NAD"))
        self.assertFalse(check("without NAD, with NADP"))
        self.assertFalse(check("native, without NAD"))

    def test_neighbors_and_cache_boundary(self):
        def residue(x):
            return SimpleNamespace(x=x, is_water=lambda: False)

        near = assembly_neighbors(lambda _, r: [("CA", [r.x, 0, 0])])
        assembly = {"A": (None, [("1", residue(2.5)), ("2", residue(6))])}
        probes = np.array([[0., 0., 0.]])
        self.assertEqual([a for a, _ in dict(near(assembly, probes))["A"][1]], ["1"])
        self.assertEqual([a for a, _ in dict(near(assembly, probes + [6, 0, 0]))["A"][1]], ["2"])
        self.assertEqual(dict(near({"A": (None, [("1", residue(3))])}, probes)), {})

    def test_scope_inheritance(self):
        review = AdditionalReview.__new__(AdditionalReview)
        review.copies, review.entities, review.targets = set(), {}, set()
        record = dict(system_id="site", candidate="TEST", apo_original=dict(sha256="x", revision="1.0"),
                      apo_observation={"instance": "1.A"}, entity_identity_route={"entity": "a"},
                      holo_identity=dict(source_sha256="h", revision="1.0", model_scope=[1], assembly="1",
                                         target_residue_instances=[["X"]], binding_instances=[["A"]]))
        from apo_supplemental_review import copy_key, candidate, target
        other = dict(record, apo_observation={"instance": "1.B"})
        review.copies.add(copy_key(record))
        self.assertTrue(review.restricted(record))
        self.assertFalse(review.restricted(other))
        review.entities[candidate(record)] = {"a"}
        self.assertTrue(review.restricted(other))
        self.assertFalse(review.restricted(dict(other, entity_identity_route={"entity": "b"})))
        review.targets.add(target(record))
        self.assertTrue(review.restricted(dict(other, candidate="NEW1")))
        self.assertFalse(review.restricted(dict(other, system_id="elsewhere")))
