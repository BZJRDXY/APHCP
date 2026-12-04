"""Keep observed target evidence bounded and report simultaneous construct blockers."""

from types import SimpleNamespace

import gemmi
import numpy as np

from apo_c_complete_site import construct_evidence
from apo_c_target_scope import observed_target_view, table


def test_observed_target_view_does_not_extend_an_incomplete_deposited_scope():
    block = gemmi.cif.read_string("""data_sample
loop_
_pdbx_unobs_or_zero_occ_atoms.PDB_model_num
_pdbx_unobs_or_zero_occ_atoms.label_asym_id
_pdbx_unobs_or_zero_occ_atoms.auth_asym_id
_pdbx_unobs_or_zero_occ_atoms.auth_seq_id
_pdbx_unobs_or_zero_occ_atoms.PDB_ins_code
_pdbx_unobs_or_zero_occ_atoms.label_comp_id
_pdbx_unobs_or_zero_occ_atoms.label_alt_id
_pdbx_unobs_or_zero_occ_atoms.label_atom_id
1 C A 301 ? ELE . O2
""").sole_block()
    a, = table(block, "_pdbx_unobs_or_zero_occ_atoms.")
    assert a["PDB_model_num"] == "1"
    identity = {"model_scope": [1]}
    members = [{"entity_type": "EntityType.NonPolymer", "instance": "1.C", "label_asym": "C",
                "author_chain": "A", "author_seq": "301", "component": "ELE", "complete_component_scope": ["C1", "C2", "O1", "O2"],
                "observed_heavy_atom_names": ["C1", "C2", "O1"], "observed_heavy_atoms": [
                    {"name": name, "altloc": alt} for name in ("C1", "C2", "O1") for alt in ("A", "B")
                ]}]
    target = {"complete": False, "edges": [], "deposited_connections": [],
              "issues": [{"reason": "TARGET_MEMBER_HEAVY_ATOMS_UNRESOLVED"}]}
    view = ({}, {}, members, np.zeros((6, 3)), [], {}, ["HOLO_TARGET_OR_SITE_ALTERNATIVES"], target)
    local, scope = observed_target_view(block, identity, view)
    assert not target["complete"] and "O2" in members[0]["complete_component_scope"]
    assert scope["unassessed_deposited_heavy_atoms"] == ["O2"] and not scope["complete_target_clearance"]
    assert [r["altloc"] for r in scope["observed_atoms_by_state"]] == ["A", "B"]
    assert [len(s["indices"]) for s in local[7]["target_conformers"]] == [3, 3]
    assert observed_target_view(block, identity, (*view[:6], ["HOLO_ROLE_UNRESOLVED"], target)) is None
    assert observed_target_view(block, identity, (*view[:7], target | {"deposited_connections": [{}]})) is None
    assert observed_target_view(block, {"model_scope": [2]}, view) is None
    members[0]["observed_heavy_atoms"].pop()
    assert observed_target_view(block, identity, view) is None


def receptor_residue(position, name, x):
    residue = gemmi.Residue()
    residue.name, residue.label_seq = name, position
    atom = gemmi.Atom()
    atom.name = "CA"
    atom.element = gemmi.Element("C")
    atom.pos = gemmi.Position(x, 0, 0)
    atom.occ = 1
    residue.add_atom(atom)
    return residue


def test_construct_check_reports_a_missing_terminal_and_observed_site_change(monkeypatch):
    import apo_c_complete_site as complete

    identity_op = SimpleNamespace(transform=gemmi.Transform())
    h = {"1.A": (identity_op, "A", [("A", receptor_residue(2, "ALA", 0)),
                                    ("A", receptor_residue(3, "VAL", 4))])}
    c = {"1.B": (identity_op, "B", [("B", receptor_residue(1, "ALA", 0)),
                                    ("B", receptor_residue(2, "PHE", 4))])}
    monkeypatch.setattr(complete, "sequence_map", lambda *args: (
        {2: 1, 3: 2}, {"unaligned_holo_positions": [1], "unaligned_candidate_positions": [],
                       "mismatches": [{"holo_label_seq": 3, "candidate_label_seq": 2}]}
    ))
    monkeypatch.setattr(complete, "unobserved_terminal_context", lambda *args: None)
    r = {"site_residues": [{"holo_instance": "1.A", "candidate_instance": "1.B", "holo_label_seq": 2,
                            "candidate_label_seq": 1}],
         "joint_chain_register": [{"holo_copy": "1.A", "candidate_copy": "1.B", "construct_scope": "DIFFERS",
                                   "holo_monomers": ("MET", "ALA", "VAL"),
                                   "candidate_monomers": ("ALA", "PHE")}]}
    errors = []
    assert construct_evidence(None, None, None, None, h, c, r, errors) is None
    assert [(e["reason"], e["side"], e["position"]) for e in errors] == [
        ("CONSTRUCT_UNOBSERVED_DIFFERENCE_SCOPE_UNRESOLVED", "holo", 1),
        ("CONSTRUCT_DIFFERENCE_CONTACTS_REQUIRED_SITE_SUPPORT", "holo", 3),
        ("CONSTRUCT_DIFFERENCE_CONTACTS_REQUIRED_SITE_SUPPORT", "candidate", 2),
    ]
