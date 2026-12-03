"""Regression for native terminal reconciliation and witnessed peripheral clearance."""
import sys
from pathlib import Path

import gemmi

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
from apo_c_component_routes import peripheral_shell_variation
from apo_c_pair import reconcile_native_ends
from apo_c_site_guard import steric_margin


def native(first, last, numbering, conflicts):
    return dict(native=[first, last], numbering=numbering, reference=[34, 34 + last-first],
                terminal_conflicts=conflicts, expression_tags=[])


def test_native_reconciliation_removes_false_tag_mismatches_but_retains_real_variant():
    core = "ACDEFGHIKLMNPQRSTWY"
    h = "MS" + core + "VHHHH"
    c = "GGGG" + core + "AQTL"
    site = [5, 7, 9]
    mapping = {i: i + 2 for i in site}
    last = len(core) + 3
    original = {"mismatches": [{"holo_label_seq": last + 1, "holo": "H"}]}
    h_end = native(2, last, "P00001-2", {str(last): ["V", "A"]})
    c_end = native(5, len(c), "P00001", {})
    fixed, report = reconcile_native_ends(h, c, mapping, original, site, h_end, c_end)
    assert {i: fixed[i] for i in site} == mapping
    assert set(fixed) == set(range(3, last+1))
    assert report["mismatches"] == [dict(holo_label_seq=last, candidate_label_seq=last+2, holo="V", candidate="A")]
    assert report["native_end_evidence"]["offset"] == 2
    assert reconcile_native_ends(h, c, mapping, original, site, h_end | {"terminal_conflicts": {}}, c_end) is None
    altered = c[:8] + "W" + c[9:]
    assert reconcile_native_ends(h, altered, mapping, original, site, h_end, c_end) is None
    moved = mapping.copy()
    moved[7] += 1
    assert reconcile_native_ends(h, c, moved, original, site, h_end, c_end) is None


def oxygen_pair(position):
    residue = gemmi.Residue()
    residue.name = "ASP"
    atom = gemmi.Atom()
    atom.name, atom.element, atom.occ = "OD2", gemmi.Element("O"), 1
    atom.pos = gemmi.Position(*position)
    residue.add_atom(atom)
    return "A", residue


def test_peripheral_shell_requires_stable_shared_donors_and_clear_actual_atoms():
    op = gemmi.Assembly.Operator()
    donors = {(1, "ASP", "O", "O"): [0, 1, 0], (2, "ASN", "OD1", "O"): [0, -1, 0]}
    atom = {"xyz": [0, 0, 0], "element": "Ca"}
    h = dict(donors=donors, atoms={"CA": atom}, bound_to_target=False)
    c = dict(donors=donors | {(1, "ASP", "OD2", "O"): [0, 2, 0]},
             atoms={"CA": atom}, bound_to_target=False)
    hr, cr = {1: oxygen_pair([1, 2, 0])}, {1: oxygen_pair([0, 2, 0])}
    target = [{"xyz": [6, 2, 0], "element": "C", "altloc": ""}]
    args = (set(donors), hr, cr, op, op, {1: 1}, target, gemmi.Transform())
    assert peripheral_shell_variation(h, c, *args)["changed_donors"] == [
        dict(holo_position=1, candidate_position=1, atom="OD2", coordinating_in="candidate")]
    assert peripheral_shell_variation(h | {"bound_to_target": True}, c, *args) is None
    hr[1] = oxygen_pair([3, 2, 0])
    assert peripheral_shell_variation(h, c, *args) is None
    assert steric_margin([[0, 0, 0]], ["C"], [[2.7, 0, 0]], ["O"]) < 0
    assert steric_margin([[0, 0, 0]], ["C"], [[4.8, 0, 0]], ["O"]) > 0
    assert steric_margin([[0, 0, 0]], ["X"], [[4.8, 0, 0]], ["O"]) is None
