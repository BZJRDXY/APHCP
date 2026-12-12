"""Post-seal failure boundaries and storage compatibility of the mixed runner."""
import errno
import json
import os
from types import SimpleNamespace

import pytest

import apo_batch_release as release
import apo_c_complete_site as complete
import apo_c_ordinary_dispatch as dispatch
import apo_c_pilot as pilot
from apo_c_site_fetch import unresolved_crystal_frame
from holo_archive_runtime import durable_json


@pytest.mark.parametrize("call", ["crystal_steric_clearance", "holo_neighborhood", "candidate_neighborhood"])
def test_crystal_grid_error_requires_a_real_known_path(call):
    context = {"message": "Grids work only with the standard orientation of crystal frame (SCALEn)"}
    definition = ("def build_neighbor_index():\n    raise RuntimeError(message)\n"
                  f"def {call}():\n    return build_neighbor_index()\n")
    exec(compile(definition, "apo_c_site_guard.py", "exec"), context)
    exec(compile(f"def real_site():\n    return {call}()", "verify_apo_c_coordinate_screen.py", "exec"), context)
    with pytest.raises(RuntimeError) as exc:
        context["real_site"]()
    assert unresolved_crystal_frame(exc.value)
    assert not unresolved_crystal_frame(RuntimeError(context["message"]))
    context["message"] = "missing file"
    with pytest.raises(RuntimeError) as other:
        context["real_site"]()
    assert not unresolved_crystal_frame(other.value)


def test_elapsed_charge_survives_a_long_idle_gap_and_does_not_reset(tmp_path, monkeypatch):
    registry = tmp_path / "dispatch_registration.json"
    durable_json(registry, {"immutable": True})
    cfg = {"dispatch_s": 120}
    clock = SimpleNamespace(epoch=1000, tick=50)
    monkeypatch.setattr(dispatch, "time", SimpleNamespace(
        time=lambda: clock.epoch, monotonic=lambda: clock.tick))
    with dispatch.dispatch_budget(tmp_path, cfg, 1000) as started:
        assert started == 50
        clock.tick += 25
    clock.epoch += 86400
    clock.tick += 86400
    with dispatch.dispatch_budget(tmp_path, cfg, 1000) as started:
        assert clock.tick - started == 25
        clock.tick += 95
    with pytest.raises(TimeoutError):
        with dispatch.dispatch_budget(tmp_path, cfg, 1000):
            pytest.fail("spent dispatch must stay closed")
    durable_json(registry, {"immutable": False})
    with pytest.raises(ValueError, match="another registration"):
        with dispatch.dispatch_budget(tmp_path, cfg, 1000):
            pytest.fail("a time receipt cannot be transferred to a different run")


def test_replacing_latest_attempt_preserves_prior_bytes(tmp_path):
    path = tmp_path / "screen.json"
    first = tmp_path / "001.json"
    second = tmp_path / "002.json"
    for n, p in enumerate((first, second), 1):
        row = {"complete_attempt": n}
        durable_json(p, row)
        complete.publish_attempt(p, path, row)
        assert os.path.samefile(path, p)
        assert json.loads(first.read_bytes()) == {"complete_attempt": 1}
    assert json.loads(path.read_bytes()) == {"complete_attempt": 2}


def test_fallback_when_linking_is_unavailable(tmp_path, monkeypatch):
    def unsupported(*args):
        raise OSError(errno.EXDEV, "multiple devices")
    monkeypatch.setattr(os, "link", unsupported)
    doc = {"a": 1}
    src, dst = tmp_path / "001.json", tmp_path / "screen.json"
    durable_json(src, doc)
    complete.publish_attempt(src, dst, doc)
    assert dst.read_bytes() == src.read_bytes()


def test_base_policy_and_independent_holds_have_distinct_origins():
    site = {"system_id": "input", "withheld": [{"status": "EXCLUDED"}]}
    assert release.withheld_stage(site, set()) == "BASE_POLICY_EXCLUDED"
    assert release.withheld_stage(site, {"input"}) == "INDEPENDENT_HOLD"
    site["withheld"].append({"status": "HOLD_COMPLETE_INTERFACE"})
    assert release.withheld_stage(site, set()) == "BASE_POLICY_HOLD"


def test_holo_sifts_pin_and_old_local_cache(tmp_path, monkeypatch):
    case = {"identity": {"pdb_id": "1ABC", "revision": "1.2"}, "pdb": "1ABC"}
    durable_json(tmp_path / "run.json", {"sifts_candidate_cache": "/example/frozen-cache"})
    monkeypatch.setattr(pilot, "uniprot_mappings", lambda root, pdb, **kw: kw)
    assert pilot.holo_uniprot_mappings(tmp_path, case) == {
        "revision": "1.2", "candidate_cache": "/example/frozen-cache"}
    old = tmp_path / "http/sifts"
    old.mkdir(parents=True)
    (old / "1abc.json").write_text("{}")
    assert pilot.holo_uniprot_mappings(tmp_path, case) == {}


def test_spatial_prefilter_keeps_cutoffs_and_distant_nonpolymer():
    import gemmi
    import numpy as np
    from apo_c_triplet_regression import component_contacts, contact_candidates

    op = SimpleNamespace(transform=gemmi.Transform())
    rows = []
    for i, (name, distance) in enumerate((("HOH", 4.0), ("ALA", 6.0), ("ALA", 6.05), ("UNK", 12.0)), 1):
        res = gemmi.Residue()
        res.seqid = gemmi.SeqId(i, " ")
        res.name = name
        res.entity_type = gemmi.EntityType.Polymer if name == "ALA" else gemmi.EntityType.NonPolymer
        atom = gemmi.Atom()
        atom.name = "CA"
        atom.element = gemmi.Element("C")
        atom.pos = gemmi.Position(distance, 0, 0)
        res.add_atom(atom)
        rows.append(("A", res))
    copies = {"1.A": (op, "A", rows)}
    site = [dict(xyz=[0, 0, 0], altloc="", name="CA", occupancy=1.0, element="C")]
    baseline = component_contacts(copies, set(), site, np.array([[0., 0., 0.]]))
    indexed = component_contacts(copies, set(), site, np.array([[0., 0., 0.]]),
                                 contact_index=contact_candidates(copies))
    assert indexed == baseline
    assert len(indexed["nearby_waters"]) == 1
    assert [row["component"] for row in indexed["nonwater"]] == ["ALA", "UNK"]


def test_mixed_queue_requires_shared_downloads_before_expanding(tmp_path, monkeypatch):
    import apo_batch_queue as queue
    monkeypatch.setattr(queue, "binding", lambda: True)
    monkeypatch.setattr(queue, "metadata_binding", lambda: True)
    monkeypatch.delenv("APO_SHARE_COMPLETE_POOL", raising=False)
    with pytest.raises(ValueError, match="shared coordinate"):
        queue.run_queue(tmp_path, tmp_path, tmp_path, 1, active_windows=8)


def test_outcome_followup_does_not_upgrade_a_scope_hold():
    from apo_window_outcomes import followup
    row = dict(continuation=[], withheld_reasons=["HOLO_ADDITIONAL_POLYMER_SCOPE"],
               state="BASE_POLICY_HOLD")
    assert followup(row) == "interface_review"
    assert followup(dict(row, continuation=["source_or_readback"])) == "technical"
    assert followup(dict(row, withheld_reasons=[], terminal_only_recorded_gap=True)) == "terminal_evidence_review"
    assert followup(dict(row, withheld_reasons=[], state="BASE_POLICY_EXCLUDED")) == "excluded_known_copies"
