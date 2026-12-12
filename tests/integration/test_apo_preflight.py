"""Cross-window gates, restart clocks and the sealed reference compatibility boundary."""
from pathlib import Path
from types import SimpleNamespace

import pytest

import apo_c_site_run as run
from apo_c_pilot import read_json, sha
from holo_archive_runtime import durable_json
from holo_v1_export import export
from verify_apo_c_coordinate_screen import store_pair_evidence


def test_complex_budget_preserves_policy_and_refuses_transfer(tmp_path):
    policy = tmp_path / "online_policy.json"
    durable_json(policy, {"stop_epoch": 200})
    signature = sha(policy)
    clock = SimpleNamespace(time=lambda: clock.wall, monotonic=lambda: clock.tick, wall=100, tick=0)
    with run.active_dispatch_time(policy, 100, 100, clock):
        clock.tick += 25
    clock.wall += 86400
    clock.tick += 86400
    with run.active_dispatch_time(policy, 100, 100, clock):
        assert run.complete_stop_epoch(tmp_path, read_json(policy)) == clock.wall + 75
        clock.tick += 75
    assert sha(policy) == signature
    with pytest.raises(TimeoutError):
        with run.active_dispatch_time(policy, 100, 100, clock):
            pytest.fail("exhausted clock was restarted")
    durable_json(policy, {"stop_epoch": 205})
    with pytest.raises(ValueError, match="another registration"):
        run.complete_stop_epoch(tmp_path, read_json(policy))


def test_system_precision_cannot_be_used_for_new_exports(tmp_path):
    with pytest.raises(ValueError, match="transformed system"):
        export(tmp_path / "new.cif", None, "TEST", "1", [1], set(), verify_system_roundoff=True)
    with pytest.raises(ValueError, match="transformed system"):
        export(tmp_path / "new.cif", None, "TEST", "1", [1], set(), verify=True,
               complete=True, expanded={"A": {}}, verify_system_roundoff=True)


def test_delivery_storage_roundtrip_corruption_and_legacy(tmp_path):
    doc = {"screen_sha256": "a" * 64, "proof": ["Å"] * 100}
    old = tmp_path / "record.evidence.json"
    compressed = tmp_path / "record.evidence.json.gz"
    for path in (old, compressed):
        store_pair_evidence(path, doc)
        assert read_json(path) == doc
    prior = sha(compressed)
    store_pair_evidence(compressed, doc)
    assert sha(compressed) == prior
    assert compressed.stat().st_size < old.stat().st_size
    compressed.write_bytes(compressed.read_bytes()[:-5])
    with pytest.raises((OSError, EOFError)):
        read_json(compressed)
    assert read_json(old) == doc


def test_isolate_held_group_reopen_after_verified_signoff(tmp_path, monkeypatch):
    import apo_batch_queue as queue
    import apo_archive_window
    root = tmp_path.resolve()
    scope = root / "qualification"
    scope.mkdir()
    launch = root / "launch"
    launch.write_text("launch")
    monkeypatch.setenv("APO_POLICY", str(launch))
    parts = ["part_000001", "part_000002"]
    freeze = root / "freeze.json"
    durable_json(freeze, {"files": {part + ".json": "" for part in parts}})
    plan = root / "scope.json"
    durable_json(plan, dict(freeze_sha256=sha(freeze), preapproved={"limited": 0, "open": 1},
                            windows={p: dict(group=g, ordinal=1) for p, g in zip(parts, ["limited", "open"])}))
    tasks = []

    def work(_, folder, part, *args, **kwargs):
        tasks.append(part)
        folder.mkdir()
        pointer = folder / "current_consumption.json"
        durable_json(pointer, {"window": part})
        return {"state": "SEALED", "pointer_sha256": sha(pointer)}

    def archive(_, part):
        if len(tasks) == 1:
            raise ValueError("bad disk")
        return {"state": "ARCHIVED_AND_REOPENED"}

    monkeypatch.setattr(queue, "run_window", work)
    monkeypatch.setattr(apo_archive_window, "archive_window", archive)
    def go():
        return queue.run_queue(launch, freeze, root, 2, qualification_plan=plan, archive_sealed=True)

    result = go()
    assert result["awaiting_qualification"] == result["sealed"] == result["archive_errors"] == 1
    assert tasks == [parts[1]]
    doc = dict(group="limited", state="INDEPENDENT_PASS", freeze_sha256=sha(freeze),
               allow_through_window=1, evidence_sha256={"launch": "0" * 64})
    durable_json(scope / "limited.json", doc)
    assert go()["awaiting_qualification"] == 1
    doc["evidence_sha256"] = {"launch": sha(launch)}
    durable_json(scope / "limited.json", doc)
    assert go()["reused"] == 1
    assert tasks == parts[::-1]
    assert not read_json(root / "queue/qualification_pending.json")["held"]
    assert go()["reused"] == 2
    assert len(tasks) == 2
    with pytest.raises(ValueError, match="environment changed"):
        queue.run_queue(launch, freeze, root, 2, archive_sealed=True)


def test_shared_assembly_scope_does_not_share_dispositions(tmp_path):
    from apo_batch_mixed import assembly_directory
    from apo_c_assembly_cache import shared_assembly
    root = tmp_path.resolve()
    shared = root / "pool"
    shared.mkdir()
    runs = [root / n / "part_000001" for n in ("a", "b")]
    assert len({assembly_directory(r, shared, "0") for r in runs}) == 2
    calls = []

    def export(_, assembly, path):
        calls.append(assembly)
        path.write_bytes(b"structure")
        return {"sha256": sha(path), "bytes": path.stat().st_size}

    def emit(run, revision):
        return shared_assembly(assembly_directory(run, shared, "1"),
                               dict(revision=revision, sha256="1" * 64), "TEST",
                               "1", 1, None, export, compress=True)

    assert emit(runs[0], "1.0") == emit(runs[1], "1.0")
    assert len(calls) == 1
    emit(runs[1], "1.1")
    assert len(calls) == 2
