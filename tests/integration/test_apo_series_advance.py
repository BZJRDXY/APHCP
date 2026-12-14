"""Two-stage interruption, stale evidence, and restart checks using isolated artifacts."""
from pathlib import Path
import hashlib
import json
import sqlite3
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))

from apo_series_advance import advance
from apo_c_pilot import sha


def emit(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value), encoding="utf8")
    return sha(path)


class ChainTest(unittest.TestCase):
    def setUp(self):
        scratch = tempfile.TemporaryDirectory()
        self.addCleanup(scratch.cleanup)
        self.root = root = Path(scratch.name).resolve()
        selection = emit(root / "selection.json", {})
        previous = emit(root / "acceptance/00/accepted.json", {"state": "ACCEPTED", "segment": 0})
        stages = []
        for n in (1, 2):
            part = "part_000001"
            series = root / "segments" / f"segment_{n:02d}"
            stage = root / "acceptance" / f"{n:02d}"
            registration = emit(series / "registration.json",
                                {"sample": dict(seed=n, first=0, extra=0, zero=0), "target": 100})
            script = series / "production.py"
            script.write_text("raise RuntimeError('duplicate dispatch')", encoding="utf8")
            freeze = emit(series / "roster/freeze.json", {})
            emit(series / "permit.json", dict(segment=n, acceptance_sha=previous,
                 selection=selection, freeze=freeze, code=sha(script)))
            actual = series / "actual"
            window = actual / part
            view = window / "current_consumption_v1"
            review = emit(window / "mixed_independent_review.json", {})
            pointer = emit(window / "current_consumption.json",
                           {"current_consumption_root": str(view), "review_sha256": review})
            inventory = emit(view / "qualified_index.json", {})
            status = emit(view / "site_outcomes.json", [])
            plan = emit(view / "continuation_plan.json", {})
            archive = emit(actual / "archives" / part / "complete.json",
                           dict(state="ARCHIVED_AND_REOPENED", pointer_sha256=pointer))
            counts = dict(sites=100, firsts=0, pairs=0, copies=0)
            seal = emit(actual / "queue" / (part + ".json"),
                        dict(counts, state="SEALED", pointer_sha256=pointer, continuation_plan_sha256=plan))
            receipt = emit(series / "compute_done.json",
                           dict(counts, state="ARCHIVED", archive_count=1, windows=1, failed=0, rc=0))
            accounting = emit(series / "windows_accounting.json", {part: {"archive_sha": archive}})
            perf = emit(series / "performance.json", dict(summary=counts, groups={"complex_peptide": {"firsts": 0}},
                        pins={"windows_accounting.json": accounting}))
            groups = dict(first=[], extra=[], zero=[], peptide_first=[])
            sample = emit(series / "audit/sample.private.json", dict(seed=n, groups=groups,
                          pins={part + ".json": [seal, pointer, review, status, inventory]}))
            audit = emit(series / "audit_summary.json", dict(selection=sample, counts=dict.fromkeys(groups, 0)))
            basis = emit(stage / "review_basis.json",
                         dict(registration=registration, audit=audit, performance=perf, seal=receipt,
                              segment=n, sample=sample, sample_hash=hashlib.sha256(b"[]").hexdigest(),
                              total=counts, selection=selection, needs_review={}, unresolved=[]))
            previous = emit(stage / "accepted.json", dict(state="ACCEPTED", segment=n, total=counts,
                            basis=basis, selection=selection))
            stages.append(dict(segment=n, freeze=freeze, scripts={}))
        self.plan = root / "plan.json"
        self.pin = emit(self.plan, dict(selection=selection, start=1, segments=stages,
                        previous=sha(root / "acceptance/00/accepted.json")))

    def run_chain(self):
        return advance(self.root, self.plan, self.pin)

    def test_pause_missing_approval_and_resume(self):
        stop = self.root / "pause.request"
        stop.touch()
        self.assertEqual(self.run_chain()["state"], "PAUSED")
        stop.unlink()
        first = self.root / "acceptance/01/accepted.json"
        prior = first.read_bytes()
        first.unlink()
        self.assertEqual(self.run_chain(), {"state": "REVIEW_REQUIRED", "segment": 1})
        first.write_bytes(prior)
        self.assertEqual(self.run_chain()["segment"], 2)
        self.assertEqual(self.run_chain()["state"], "ACCEPTED")

    def test_archive_changed(self):
        emit(self.root / "segments/segment_01/actual/archives/part_000001/complete.json", {})
        with self.assertRaises(ValueError):
            self.run_chain()

    def prepare_dispatch(self):
        plan = json.loads(self.plan.read_bytes())
        for spec in plan["segments"]:
            n = spec["segment"]
            folder = self.root / "segments" / f"segment_{n:02d}"
            receipt = self.root / f"acceptance/{n:02d}/accepted.json"
            (folder / "permit.json").unlink()
            (folder / "actual").rename(folder / "prepared")
            for name, target in (("production", folder / "compute_done.json"),
                                 ("quality", folder / "audit_summary.json"),
                                 ("finalize", folder / "performance.json"), ("review", receipt)):
                target.rename(folder / (name + ".fixture"))
                script = folder / (name + ".py")
                lines = ["from pathlib import Path", "import os", "assert os.environ['APO_PREVIOUS_ACCEPTANCE']"]
                if name == "production":
                    lines.append("Path('prepared').rename('actual')")
                lines.append(f"Path('{name}.fixture').rename({str(target)!r})")
                script.write_text("\n".join(lines), encoding="utf8")
                spec["scripts"][name] = dict(path=script.relative_to(self.root).as_posix(), sha256=sha(script))
        self.pin = emit(self.plan, plan)

    def test_dispatch_two_prepared_segments_then_resume(self):
        self.prepare_dispatch()
        self.assertEqual(self.run_chain()["state"], "ACCEPTED")
        self.assertEqual(self.run_chain()["segment"], 2)

    def test_changed_command_stops_before_permit(self):
        self.prepare_dispatch()
        folder = self.root / "segments/segment_01"
        (folder / "quality.py").write_text("raise AssertionError", encoding="utf8")
        with self.assertRaises(ValueError):
            self.run_chain()
        self.assertFalse((folder / "permit.json").exists())

    def test_stale_permit(self):
        permit = self.root / "segments/segment_02/permit.json"
        emit(permit, dict(json.loads(permit.read_bytes()), acceptance_sha="0" * 64))
        with self.assertRaises(ValueError):
            self.run_chain()

    def register_release(self):
        self.prepare_dispatch()
        release = self.root / "release"
        release.mkdir()
        index = release / "archived_chains.sqlite3"
        db = sqlite3.connect(index)
        db.execute("CREATE TABLE sequence_chain(pdb, entity, sequence_hash)")
        db.execute("CREATE TABLE accession_chain(pdb, entity, accession)")
        db.close()
        plan = json.loads(self.plan.read_bytes())
        plan["release"] = emit(release / "pinned_release.json", {"files": {index.name: sha(index)}})
        self.pin = emit(self.plan, plan)
        return index

    @unittest.skipIf(sys.platform == "win32", "production directory symlinks use Linux")
    def test_provision_both_segments(self):
        index = self.register_release()
        self.assertEqual(self.run_chain()["state"], "ACCEPTED")
        for folder in (self.root / "segments").iterdir():
            self.assertTrue((folder / "release" / index.name).samefile(index))
            for name in ("cpu-slots", "metadata-slots"):
                self.assertTrue((folder / name).is_dir())

    def test_wrong_index_blocks_compute(self):
        index = self.register_release()
        index.write_bytes(b"wrong revision")
        with self.assertRaisesRegex(ValueError, "fingerprint"):
            self.run_chain()
        self.assertFalse((self.root / "segments/segment_01/compute_done.json").exists())
