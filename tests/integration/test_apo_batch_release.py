import json
import sqlite3

import pytest

from apo_batch_release import freeze, sealed
from apo_c_complete_site import check_assignment


def test_freeze_tail_and_atomic_duplicate_failure(tmp_path):
    src = tmp_path / "input.jsonl"
    catalog = tmp_path / "catalog"
    catalog.touch()

    def row(n):
        return json.dumps(
            dict(
                id=f"holo:1ABC:{n}",
                pdb="1ABC",
                identity={"pdb_id": "1ABC"},
                source_uri="src",
                system_uri="obs",
            )
        )

    src.write_text("\n".join(row(i) for i in range(101)))
    target = tmp_path / "frozen"
    freeze(src, catalog, target)
    assert len(json.loads((target / "part_000001.json").read_text())) == 100
    assert len(json.loads((target / "part_000002.json").read_text())) == 1
    src.write_text(src.read_text() + "\n" + row(0))
    with pytest.raises(sqlite3.IntegrityError):
        freeze(src, catalog, tmp_path / "other")
    assert not (tmp_path / "other").exists()


def test_corresponding_site_with_unresolved_projection_stays_limited():
    m = dict(
        assignment=[["1.A", "1.B"]],
        site_residues=[dict(holo_instance="1.A", holo_label_seq=12)],
        joint_chain_register=[dict(holo_copy="1.A", candidate_copy="1.B")],
        mapped_site_observation="NO_MEASURED_NEAR_NONWATER",
        local_pocket_ca_rmsd_A=5.7,
        global_ca_rmsd_A=2.0,
    )
    view = ({}, None, None, None, None, {("1.A", 12)}, [], {"complete": True})
    value = check_assignment(view, None, None, None, m)
    assert value["status"] == "COMPLETE_SITE_REQUIREMENTS_UNRESOLVED"
    assert value["correspondence_evidence"]["standard_delivery_licensed"] is False
    for extra in (
        dict(site_residues_with_missing_or_different_atoms=[12]),
        dict(joint_chain_register=[]),
    ):
        assert "correspondence_evidence" not in check_assignment(
            view, None, None, None, m | extra
        )


def test_incomplete_run_cannot_be_released(tmp_path):
    (tmp_path / "dispatch_closeout.json").write_text(
        json.dumps({"screen": {"state": "paused"}})
    )
    with pytest.raises(ValueError, match="incomplete dispatch"):
        sealed(tmp_path)
