"""Exercise bounded parallel dispatch and restart with mixed outcomes."""
import json
from threading import Barrier, Lock

import pytest

import apo_batch_queue as queue


def test_parallel_queue_resumes_only_failed_or_unstarted_windows(tmp_path, monkeypatch):
    seed = tmp_path / "freeze.json"
    launcher = tmp_path / "launch"
    policy = tmp_path / "policy.json"
    pool = tmp_path / "pool"
    pool.mkdir()
    names = [f"part_{i:06}" for i in range(1, 6)]
    seed.write_text(json.dumps({"files": {f"{part}.json": "" for part in names}}))
    launcher.write_text("frozen launcher")
    policy.write_text("frozen policy")
    monkeypatch.setenv("APO_POLICY", str(policy))
    monkeypatch.setenv("APO_POOL", str(pool))
    monkeypatch.setenv("APO_CPU_BUDGET_ROOT", str(pool))
    monkeypatch.setenv("APO_CPU_TASK_LIMIT", "4")
    monkeypatch.setenv("APO_METADATA_BUDGET_ROOT", str(pool))
    monkeypatch.setenv("APO_METADATA_REQUEST_LIMIT", "2")
    active = 0
    peak = 0
    state = tmp_path / "work"
    lock = Lock()
    concurrent = Barrier(2, timeout=3)
    called = []
    broken = {names[0]}

    def fake(launcher, root, part, log, freeze, **extra):
        nonlocal active, peak
        with lock:
            active += 1
            peak = max(active, peak)
            called.append(part)
            first_wave = len(called) <= 2
        try:
            if first_wave:
                concurrent.wait()
            if part in broken:
                raise ValueError("fixture readback blocked")
            root.mkdir(parents=True, exist_ok=True)
            pointer = root / "current_consumption.json"
            pointer.write_text(part)
            return {"state": "SEALED", "pointer_sha256": queue.sha(pointer)}
        finally:
            with lock:
                active -= 1

    monkeypatch.setattr(queue, "run_window", fake)
    one = queue.run_queue(launcher, seed, state, 3, active_windows=2)
    assert one["started"] == 3 and one["sealed"] == 2 and one["needs_attention"] == 1
    assert peak == 2 and sorted(called) == names[:3]
    retained = [state / "queue" / (p + ".json") for p in names[1:3]]
    snapshots = [queue.sha(p) for p in retained]

    broken.clear()
    done = queue.run_queue(launcher, seed, state, 5, active_windows=2)
    assert done["started"] == 3 and done["reused"] == 2 and done["sealed"] == 3
    assert [queue.sha(p) for p in retained] == snapshots
    monkeypatch.setenv("APO_ORDINARY_READBACK_WORKERS", "4")
    with pytest.raises(ValueError, match="environment changed"):
        queue.run_queue(launcher, seed, state, 1, active_windows=2)
