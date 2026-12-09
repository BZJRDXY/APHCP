"""Regression boundaries for independent experimental use and peptide chemistry."""

import hashlib
import json

import gemmi
import pytest

from apo_c_copy_route import nearby_copy_can_be_measured
from apo_c_target_scope import load_target_ccd, observed_peptide_terminus
from apo_c_use_decisions import UseDecisions, apo_key, holo_key


def test_direct_unbound_is_not_a_gate_on_structural_apo():
    observed = {"assembly": "1", "model": 1, "instance": "1.A"}
    holo = {"revision": "1.1", "source_sha256": "1" * 64, "assembly": "1",
            "model_scope": [1], "target_residue_instances": [["1.L", "L", "1", "2", "A", "201", "GLY"]]}
    pair = {"system_id": "holo:1ABC:one", "candidate": "2XYZ", "holo_identity": holo,
            "apo_original": {"revision": "1.2", "sha256": "2" * 64}, "apo_observation": observed}
    audit = {"target_projection": "MEASURED_NO_OVERLAP"}
    explicit = {"status": "EXPLICIT_UNBOUND", "evidence": [{"basis": "TARGET_EXPLICITLY_ABSENT_IN_DEPOSITION"}]}
    doc = {"schema_version": 1, "version": "test", "decisions": []}
    plain = UseDecisions(doc, {"version": "test", "sha256": "f" * 64})
    assert plain.record(pair, audit)["empty_site_use"]["status"] == "ELIGIBLE"
    assert plain.record(pair, audit)["direct_unbound_use"]["status"] == "NOT_ESTABLISHED"
    assert plain.record(pair | {"candidate_experiment": explicit}, audit)["direct_unbound_use"]["status"] == "ELIGIBLE"
    decision = {"use": "DIRECT_UNBOUND", "system_id": pair["system_id"], "status": "EXCLUDED",
                "holo": holo_key(holo), "apo": apo_key("2XYZ", pair["apo_original"], observed),
                "reason": "SAME_SITE_LIGAND_ADDED", "evidence": {"source": "frozen original"},
                "effective_utc": "1970-01-01T00:00:00+00:00"}
    policy = UseDecisions(doc | {"decisions": [decision]}, plain.binding)
    restricted = policy.record(pair | {"candidate_experiment": explicit}, audit)
    assert restricted["empty_site_use"]["status"] == "ELIGIBLE"
    assert restricted["direct_unbound_use"]["status"] == "EXCLUDED"
    independent = pair | {"apo_observation": observed | {"instance": "1.B"}, "candidate_experiment": explicit}
    assert policy.record(independent, audit)["direct_unbound_use"]["status"] == "ELIGIBLE"
    assert policy.record(independent, {"target_projection": "MEASURED_OVERLAP"})["empty_site_use"]["status"] == "EXCLUDED"


def test_frozen_ccd_cannot_silently_use_different_bytes(tmp_path):
    doc = {"schema": "wwpdb_ccd_target_definitions_v1", "source_sha256": "a" * 64, "version": "frozen",
           "components": {"GLY": {"heavy_atoms": ["C", "CA", "N", "O", "OXT"], "bonds": []}}}
    path = tmp_path / "ccd.json"
    path.write_text(json.dumps(doc), encoding="utf-8")
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    assert load_target_ccd(str(path), digest)["components"]["GLY"]["heavy_atoms"][-1] == "OXT"
    path.write_text("{}", encoding="utf-8")
    load_target_ccd.cache_clear()
    with pytest.raises(ValueError, match="fingerprint"):
        load_target_ccd(str(path), digest)


def test_oxygen_route_requires_valid_terminus_and_remains_limited():
    def member(n, x, expected):
        return {"instance": "1.L", "label_asym": "L", "author_chain": "L", "author_seq": str(n),
                "component": "GLY", "entity_type": str(gemmi.EntityType.Polymer),
                "complete_component_scope": expected, "observed_heavy_atom_names": ["N", "CA", "C", "O"],
                "observed_heavy_atoms": [{"name": a, "altloc": "", "xyz": [x + i / 3, 0, 0]}
                                         for i, a in enumerate(["N", "CA", "C", "O"])]}

    first = member(1, 0, ["N", "CA", "C", "O"])
    last = member(2, 2, ["N", "CA", "C", "O", "OXT"])
    key = ["1.L", "L", "2", "GLY"]
    target = {"complete": False, "issues": [{"reason": "TARGET_MEMBER_HEAVY_ATOMS_UNRESOLVED"}],
              "edges": [{"members": [["1.L", "L", "1", "GLY"], key], "atoms": ["C", "N"]}],
              "terminal_chemistry": [{"member": key, "status": "PEPTIDE_C_TERMINAL_OXT_UNOBSERVED",
                                      "ccd_carboxyl_supported": True}]}
    view = ({}, {}, [first, last], None, None, None, ["TARGET_MEMBER_HEAVY_ATOMS_UNRESOLVED"], target)
    reduced, evidence = observed_peptide_terminus(view)
    assert evidence["unassessed_deposited_heavy_atoms"] == ["OXT"]
    assert evidence["complete_target_clearance"] is False
    assert len(reduced[7]["target_conformers"][0]["indices"]) == 8
    assert "OXT" in last["complete_component_scope"] and target["complete"] is False
    blocked = target | {"issues": target["issues"] + [{"reason": "EXTERNAL_COVALENT_TARGET_SCOPE"}]}
    assert observed_peptide_terminus((*view[:7], blocked)) is None
    assert observed_peptide_terminus((*view[:7], target | {"terminal_chemistry": []})) is None


def test_three_complete_exact_residues_are_proposed_for_readback_only():
    rows = [{"candidate_label_seq": i} for i in range(3)]
    decision = {"status": "REVIEW", "reasons": ["NONWATER_CONTACT_IN_MAPPED_SITE"],
                "identity_basis": "SAME_DEPOSITED_CONSTRUCT_AND_SITE", "local_alignment_ca_count": 3,
                "local_ca_rmsd_A": None, "unresolved_nonwater_contacts": [{"kind": "polymer"}]}
    item = {"status": "ACTUAL_CONTACTS_MEASURED", "decision": decision, "mapped_site": rows}
    assert not nearby_copy_can_be_measured(item)
    assert nearby_copy_can_be_measured(item, allow_three_anchor=True)
    assert not nearby_copy_can_be_measured(item | {"mapped_site": rows[:2]}, allow_three_anchor=True)
    assert not nearby_copy_can_be_measured(item | {"decision": decision | {"identity_basis": "SIFTS_CHAIN"}}, allow_three_anchor=True)
    assert not nearby_copy_can_be_measured(item | {"decision": decision | {"incomplete_site_altloc_positions": [1]}}, allow_three_anchor=True)
