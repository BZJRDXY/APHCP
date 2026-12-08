"""Regression cases for complete-site occupancy and readback mechanisms."""

from copy import deepcopy
from types import SimpleNamespace

import gemmi
import numpy as np
import pytest

import apo_c_complete_site as complete


def neighbor(x, occupancy):
    residue = gemmi.Residue()
    residue.name = "CTX"
    residue.seqid = gemmi.SeqId("5")
    residue.subchain = "B"
    residue.entity_type = gemmi.EntityType.NonPolymer
    atom = gemmi.Atom()
    atom.name = "C1"
    atom.element = gemmi.Element("C")
    atom.occ = occupancy
    atom.pos = gemmi.Position(x, 0, 0)
    residue.add_atom(atom)
    return residue


def two_projections(reverse):
    points = [np.array([[0., 0., 0.]]), np.array([[.8, 0., 0.]])]
    return points[::-1] if reverse else points


@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("method", ["ELECTRON MICROSCOPY", "X-RAY DIFFRACTION"])
@pytest.mark.parametrize(("atom_x", "expected"), [(3.7, complete.HOLD), (4.4, complete.EMPTY)])
def test_all_placements_check_zero_occupancy(monkeypatch, reverse, method, atom_x, expected):
    model = gemmi.Model(1)
    chain = gemmi.Chain("B")
    residue = neighbor(atom_x, 0.)
    chain.add_residue(residue)
    model.add_chain(chain)
    structure = gemmi.Structure()
    structure.add_model(model)
    structure.cell = gemmi.UnitCell(40, 40, 40, 90, 90, 90)
    structure.spacegroup_hm = "P 1"

    points = np.array([[0., 0., 0.]])
    anchors = np.array([[0., 0., 0.], [1., 0., 0.], [0., 1., 0.]])
    projections = two_projections(reverse)
    monkeypatch.setattr(complete, "footprint_anchors", lambda *args: (anchors, anchors))
    monkeypatch.setattr(complete, "placements", lambda *args: (projections[0], projections[1:]))
    op = SimpleNamespace(transform=gemmi.Transform())
    copies = {"Y": (op, "Y", []), "1.B": (op, "B", [("B", residue)])}
    view = ({}, None, [{"observed_heavy_atoms": [{"element": "C"}]}],
            points, [], {}, [], {"complete": True})
    measured = {"assignment": [("X", "Y")], "site_residues": [{"holo_instance": "X"}],
                "global_ca_rmsd_A": 0, "local_pocket_ca_rmsd_A": 0}
    result = complete.check_assignment(view, structure, copies, "1", measured, method=method)
    assert result["status"] == expected
    assert result["target_state_decisions"][0]["crystal_status"] == (
        complete.EMPTY if method == "X-RAY DIFFRACTION" else "NOT_APPLICABLE_NONCRYSTALLOGRAPHIC"
    )
    indexed = complete.check_assignment(
        view, structure, copies, "1", measured, method=method,
        assembly_index=lambda: complete.assembly_residue_index(copies, None))
    assert indexed == result
    contacts = result["assembly"]["zero_occupancy_contacts"]
    if expected == complete.HOLD:
        contact, = contacts
        assert contact["atom"] == "C1" and contact["xyz"] == [3.7, 0., 0.]
        assert contact["projection_hits"][0]["projection_index"] == (0 if reverse else 1)
        assert contact["projection_hits"][0]["distance_A"] == pytest.approx(2.9)
    else:
        assert contacts == []


@pytest.mark.parametrize("reverse", [False, True])
def test_positive_occupancy_prefilter_uses_all_placements(reverse):
    op = SimpleNamespace(transform=gemmi.Transform())
    copies = {"1.B": (op, "B", [("B", neighbor(6.5, 1.))])}
    result = complete.partner_clearance(None, copies, 1, [("X", "Y")], two_projections(reverse), ["C"])
    assert result["status"] == complete.EMPTY
    assert result["surface_margin_A"] == pytest.approx(5.7 - 2 * gemmi.Element("C").vdw_r)
    indexed = complete.assembly_residue_index(copies, None)
    assert complete.partner_clearance(None, copies, 1, [("X", "Y")], two_projections(reverse),
                                      ["C"], residue_index=indexed) == result


def test_same_assignment_cannot_inherit_a_different_repair():
    anchor = {"holo_instance": "1.A", "candidate_instance": "1.B",
              "holo_label_seq": 5, "candidate_label_seq": 8}
    evidence = {"omitted_direct_anchor": anchor, "per_required_side": {"1.A": {
                    "retained_direct_anchors": [anchor | {"holo_label_seq": 6, "candidate_label_seq": 9}],
                    "support_anchors": [anchor | {"holo_label_seq": 7, "candidate_label_seq": 10}]}},
                "mapped_local_support": [], "trials": [{"rmsd_A": .1}], "receptor_conformer_index": 0}
    first = {"status": complete.EMPTY, "assignment": [["1.A", "1.B"]], "projections": 1,
             "site_rows": [dict(anchor)], "local_alignment_trials": [evidence],
             "target_state_decisions": [{"atom_indices": [0], "member_altlocs": [], "status": complete.EMPTY}],
             "target_placement_xyz_A": [[[1., 2., 3.]]], "target_reference_xyz_A": [[1., 2., 3.]]}
    reply = deepcopy(first)
    reply["target_placement_xyz_A"][0][0][0] += complete.READBACK_TOLERANCE_A / 2
    assert complete.complete_readback_difference(first, reply) is None
    reply["target_placement_xyz_A"][0][0][0] += complete.READBACK_TOLERANCE_A
    assert complete.complete_readback_difference(first, reply) == "target_placement_xyz_A"
    for field in ("omitted_direct_anchor", "retained_direct_anchors", "support_anchors"):
        reply = deepcopy(first)
        trial = reply["local_alignment_trials"][0]
        changed = trial["omitted_direct_anchor"] if field == "omitted_direct_anchor" else (
            trial["per_required_side"]["1.A"][field][0]
        )
        changed["candidate_label_seq"] += 1
        assert complete.complete_readback_difference(first, reply) == "local_alignment_trials"
    reply = deepcopy(first)
    reply["target_state_decisions"][0]["member_altlocs"] = ["B"]
    assert complete.complete_readback_difference(first, reply) == "target_state_decisions"


def check_projection_order(monkeypatch, points, projections, method, structure):
    anchors = np.array([[0., 0., 0.], [1., 0., 0.], [0., 1., 0.]])
    monkeypatch.setattr(complete, "footprint_anchors", lambda *args: (anchors, anchors))
    monkeypatch.setattr(complete, "placements", lambda *args: (projections[0], projections[1:]))
    op = SimpleNamespace(transform=gemmi.Transform())
    copies = {"Y": (op, "Y", [])}
    view = ({}, None, [{"observed_heavy_atoms": [{"element": "C"} for _ in points]}],
            points, [], {}, [], {"complete": True})
    measured = {"assignment": [("X", "Y")], "site_residues": [{"holo_instance": "X"}],
                "global_ca_rmsd_A": 0, "local_pocket_ca_rmsd_A": 0}
    return complete.check_assignment(view, structure, copies, "1", measured, method=method)


@pytest.mark.parametrize("moves", [(0.8, 0, 1.6), (1.6, 0, .8)])
@pytest.mark.parametrize("difference", [0., .9])
def test_target_fit_reference_is_independent_of_the_placements_order(monkeypatch, moves, difference):
    points = np.array([[.8, 0., 0.]])
    projections = [np.array([[x + (difference if x == 1.6 else 0), 0., 0.]]) for x in moves]
    result = check_projection_order(monkeypatch, points, projections, "ELECTRON MICROSCOPY",
                                    [SimpleNamespace(num=1)])
    assert result["max_target_shift_from_reference_A"] == pytest.approx(.8 + difference)
    assert result["status"] == (complete.EMPTY if difference == 0 else "COMPLETE_TARGET_PLACEMENT_NOT_STABLE")


@pytest.mark.parametrize("reverse", [False, True])
def test_mixed_crystal_placements_are_held_in_both_orders(monkeypatch, reverse):
    physical = neighbor(-1.5, 1.)
    for n, y in enumerate((-0.4, 0.4), 2):
        atom = gemmi.Atom()
        atom.name = f"C{n}"
        atom.element = gemmi.Element("C")
        atom.occ = 1.
        atom.pos = gemmi.Position(-1.5, y, 0.)
        physical.add_atom(atom)
    physical_chain = gemmi.Chain("B")
    physical_chain.add_residue(physical)
    model = gemmi.Model(1)
    model.add_chain(physical_chain)
    structure = gemmi.Structure()
    structure.add_model(model)
    structure.cell = gemmi.UnitCell(40, 40, 40, 90, 90, 90)
    structure.spacegroup_hm = "P 1"
    points = np.array([[0., y, 0.] for y in (0, -.4, .4)])
    projections = [points, points + np.array([1.4, 0., 0.])]
    result = check_projection_order(monkeypatch, points, projections[::-1] if reverse else projections,
                                    "X-RAY DIFFRACTION", structure)
    assert result["crystal"]["projection_statuses"] == (
        [complete.EMPTY, complete.OUT] if reverse else [complete.OUT, complete.EMPTY]
    )
    assert result["status"] == complete.HOLD
