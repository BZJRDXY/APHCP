import pytest

import apo_c_site_fetch as fetch
from apo_c_pilot import read_json
from apo_c_screen_evidence import read_screen_evidence, store_screen_evidence
from holo_archive_runtime import ArchiveAdmissionTimeout


def test_compressed_evidence_preserves_bytes_and_rejects_tampering(tmp_path):
    value = {"assembly": "12", "reasons": ["占据未决"] * 100}
    result = store_screen_evidence(tmp_path, value, compress=True)
    assert read_screen_evidence(tmp_path, result) == value
    assert not (tmp_path / "evidence.json").exists()
    invalid = {"evidence_storage": dict(result["evidence_storage"], sha256="0" * 64)}
    with pytest.raises(ValueError, match="hash differs"):
        read_screen_evidence(tmp_path, invalid)


def test_slot_waits_and_real_requests_have_separate_budgets(tmp_path, monkeypatch):
    pin = {"pdb": "1ABC", "revision": "1.2"}
    calls = []

    class Archive:
        def request(self, url, kind, output, seconds, trace, *, queue_deadline, **kwargs):
            calls.append(kind)
            if len(calls) <= 2:
                trace.update(phase="QUEUE", http_started=False, exit_code=28, body_bytes=0)
                raise ArchiveAdmissionTimeout("fixture wait")
            trace.update(phase="HTTP", http_started=True, exit_code=28, body_bytes=0)
            raise TimeoutError("fixture actual transfer")

    monkeypatch.setattr(fetch.time, "sleep", lambda delay: None)
    result = fetch.fetch_one(tmp_path, pin, Archive(), 2, 90)
    assert result["origin"] == "fetch_incomplete"
    attempts = sorted(tmp_path.glob("pinned_fetch/*/attempt-*/transfer.json"))
    assert [read_json(p)["http_started"] for p in attempts] == [False, False, True, True]
    assert fetch.fetch_one(tmp_path, pin, Archive(), 2, 90)["origin"] == "fetch_incomplete"
    assert calls == ["get"] * 4


def test_local_wait_exhaustion_keeps_a_distinct_continuation(tmp_path, monkeypatch):
    calls = []

    class Saturated:
        def request(self, *args, **options):
            trace = args[4]
            trace.update(phase="QUEUE", http_started=False, exit_code=28)
            calls.append(1)
            raise ArchiveAdmissionTimeout("fixture wait")

    monkeypatch.setattr(fetch.time, "sleep", lambda delay: None)
    pin = {"pdb": "1ABC", "revision": "1.2"}
    for _ in range(2):
        result = fetch.fetch_one(tmp_path, pin, Saturated(), 2, 90)
        assert result["origin"] == "archive_slot_queue_exhausted"
    assert len(calls) == 4
