"""Regression controls for scoped publication, reference reuse and structure storage."""

import gzip
import hashlib
import json
from types import SimpleNamespace

import pytest

import apo_batch_release as release
import apo_c_holo_reference as holo
import apo_c_use_decisions as policy
import apo_c_pilot as pilot
from apo_c_assembly_cache import compress_assembly
from holo_v1_export import coordinate_roundoff


def test_ordinary_release_never_falls_back_from_a_final_pointer(tmp_path, monkeypatch):
    run = tmp_path
    ordinary = run / "ordinary"
    ordinary.mkdir()
    for name in ("dispatch_registration.json", "mixed_routes.json"):
        (run / name).write_text("{}")
    child_pointer = ordinary / "current_consumption.json"
    child_pointer.write_text("{}")
    early = run / "ordinary_available.json"
    files = {name: pilot.sha(run / name) for name in
             ("dispatch_registration.json", "mixed_routes.json", "ordinary/current_consumption.json")}
    early.write_text(json.dumps({"files": files}))

    def consumer(root):
        if not (root / "current_consumption.json").is_file():
            raise ValueError("current release unreadable")
        return root, SimpleNamespace(independent_version="reviewed")

    monkeypatch.setattr(release, "current_consumer", consumer)
    monkeypatch.setattr(release, "current_index", lambda view, *a, **k: {"view": view.name})
    assert release.consume_available(run) == {"state": "ORDINARY_AVAILABLE", "result": {"view": ordinary.name}}
    child_pointer.write_text('{"changed":true}')
    with pytest.raises(ValueError, match="no longer matches"):
        release.consume_available(run)
    pointer = run / "current_consumption.json"
    pointer.write_text("{}")
    assert release.consume_available(run) == {"state": "SEALED", "result": {"view": run.name}}
    pointer.unlink()
    (run / "current_consumption_vsealed").mkdir()
    with pytest.raises(ValueError, match="current release unreadable"):
        release.consume_available(run)


def test_scoped_sifts_requires_matching_revision_and_does_not_reuse_negative(tmp_path, monkeypatch):
    calls = []

    def response(url, **kwargs):
        calls.append(url)
        entry = url.rsplit("/", 1)[-1]
        empty = entry == "2zzz"
        payload = ({"message": "Requested endpoint does not contain any data"} if empty else
                   {entry: {"UniProt": {"P12345": {"mappings": [{"entity_id": 1}]}}}})
        return SimpleNamespace(status_code=404 if empty else 200, url=url, headers={},
                               content=json.dumps(payload).encode())

    monkeypatch.setattr(pilot.requests, "get", response)
    pool = tmp_path / "frozen"
    a, b = tmp_path / "a", tmp_path / "b"
    m1, _ = pilot.uniprot_mappings(a, "1ABC", revision="1.2", candidate_cache=pool)
    m2, evidence = pilot.uniprot_mappings(b, "1ABC", revision="1.2", candidate_cache=pool)
    assert m1 == m2 and evidence["shared_sifts_cache"] and len(calls) == 1
    pilot.uniprot_mappings(b, "1ABC", revision="1.3", candidate_cache=pool)
    assert len(calls) == 2
    for d in (a, b):
        assert pilot.uniprot_mappings(d, "2ZZZ", revision="1.2", candidate_cache=pool)[0] == {}
    assert len(calls) == 4


def test_holo_reference_signatures_invalidate_cache_and_reject_disappearance(tmp_path, monkeypatch):
    original = tmp_path / "source.cif"
    original.write_text("original")
    checksum = pilot.sha(original)
    meta = {"path": str(original), "sha256": checksum}
    ref = {"holo_identity": {"source_sha256": checksum}, "holo_original": str(original),
           "holo_system": meta, "holo_source_mapping": meta, "holo_assembly": None}
    calls = []

    def audit(ref):
        calls.append(True)
        holo.check_reference_file(ref["holo_original"], ref["holo_identity"]["source_sha256"])
        return (), {}, 1

    monkeypatch.setattr(holo, "_inspect", audit)
    args = json.dumps(ref, sort_keys=True)
    for _ in range(2):
        assert holo._verified_inspection(args, holo.reference_signatures(ref))[2] == 1
    assert len(calls) == 1
    original.write_text("modified")
    with pytest.raises(holo.HoloReferenceFileError, match="SHA256_MISMATCH"):
        holo._verified_inspection(args, holo.reference_signatures(ref))
    original.unlink()
    with pytest.raises(holo.HoloReferenceFileError, match="MISSING"):
        holo.reference_signatures(ref)


def test_coordinate_roundoff_keeps_exact_noncoordinate_fields():
    a = {"Cartn_x": "2.000001", "occupancy": "1.0"}
    b = {"Cartn_x": "2.000000", "occupancy": "1.0"}
    assert coordinate_roundoff([a], [b]) == {"coordinate_values_different": 1,
                                            "max_serialization_delta_A": 1e-6}
    with pytest.raises(ValueError):
        coordinate_roundoff([a | {"occupancy": "0.9"}], [b])
    with pytest.raises(ValueError):
        coordinate_roundoff([a | {"Cartn_x": "2.000002"}], [b])


def test_derived_gzip_retains_exact_cif_bytes(tmp_path):
    source, target = tmp_path / "source.cif", tmp_path / "target.cif.gz"
    raw = b"data_test\n_atom_site.id 1\n" * 40
    source.write_bytes(raw)
    assert compress_assembly(source, target) == hashlib.sha256(raw).hexdigest()
    assert gzip.decompress(target.read_bytes()) == raw


def test_retained_ordinary_locator_uses_final_mixed_policy(tmp_path, monkeypatch):
    mixed = tmp_path
    child = mixed / "ordinary"
    before = child / "current_consumption_vold"
    before.mkdir(parents=True)
    final = mixed / "current_consumption_vnew"
    final.mkdir()
    (mixed / "ordinary_available.json").write_text("{}")
    (mixed / "discovery_outcomes.json").write_text("{}")
    (final / "discovery_outcomes.json").write_text("{}")
    pointer = mixed / "current_consumption.json"
    pointer.write_text(json.dumps(dict(current_consumption_root=str(final), policy={})))
    checked = object()
    monkeypatch.setattr(policy, "current_decisions", lambda root, **kw: checked if root == final else None)
    assert policy.current_consumer(before) == (final, checked)
    assert policy.current_consumer(child) == (final, checked)
    pointer.unlink()
    with pytest.raises(policy.UsePolicyError, match="CURRENT_CONSUMPTION_MISSING"):
        policy.current_consumer(before)
