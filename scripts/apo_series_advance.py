"""Execute a pre-registered sequence of frozen, independently reviewed Apo stages.

The runner only accepts an already established acceptance chain. Commands are
fixed by the plan digest and executed directly, never via a shell.
"""
import argparse
from contextlib import closing
import json
import os
from pathlib import Path
import sqlite3
import subprocess
import sys

from apo_c_pilot import sha
from apo_c_site_run import writer_lock
from apo_series_reconcile import segment_summary, require, checked
from holo_archive_runtime import durable_json


def prepare_stage_paths(root, folder, release_pin):
    """Provision missing local dependencies without redirecting an existing binding."""
    require(folder.resolve(strict=True) == folder, "redirected segment")
    release = root / "release"
    manifest = checked(release / "pinned_release.json", release_pin)
    filename = "archived_chains.sqlite3"
    index = release / filename
    expected = manifest["files"][filename]
    require(sha(index) == expected, "chain index fingerprint differs")
    with closing(sqlite3.connect(index.resolve().as_uri() + "?mode=ro&immutable=1", uri=True)) as db:
        require(db.execute("PRAGMA quick_check").fetchall() == [("ok",)], "invalid chain index")
        db.execute("SELECT pdb, entity, sequence_hash FROM sequence_chain LIMIT 0")
        db.execute("SELECT pdb, entity, accession FROM accession_chain LIMIT 0")
    alias = folder / "release"
    if not os.path.lexists(alias):
        alias.symlink_to(release, target_is_directory=True)
    require(alias.resolve(strict=True) == release.resolve(strict=True)
            and sha(alias / filename) == expected, "wrong stage release")
    for name in ("cpu-slots", "metadata-slots"):
        slots = folder / name
        require(slots.resolve() == slots, "redirected worker directory")
        slots.mkdir(mode=0o700, exist_ok=True)
        require(os.access(slots, os.W_OK | os.X_OK), "worker directory inaccessible")


def run_stage(root, spec, name, expected, lock, previous):
    script = root / spec["scripts"][name]["path"]
    folder = root / "segments" / f"segment_{spec['segment']:02d}"
    require(script.resolve(strict=True) == folder / (name + ".py"), "foreign stage command")
    require(sha(script) == spec["scripts"][name]["sha256"], "stage command changed")
    env = dict(os.environ, APO_PREVIOUS_ACCEPTANCE=previous, APO_SERIES_PLAN_SHA256=expected)
    with (script.parent / (name + ".log")).open("ab") as log:
        subprocess.run([sys.executable, "-B", str(script)], env=env, cwd=script.parent,
                       check=True, pass_fds=(lock,) if os.name != "nt" else (), stdout=log, stderr=log)


def advance(root, plan, digest):
    """Resume at the next unsealed step, stopping at missing or stale evidence."""
    root = root.resolve(strict=True)
    with writer_lock(root / "supervisor.lock") as lease:
        config = checked(plan, digest)
        previous = config["previous"]
        chain = []
        start = config["start"]
        require(start >= 1 and config["segments"], "empty series")
        require(sha(root / "selection.json") == config["selection"], "roster changed")
        anchor = root / "acceptance" / f"{start-1:02d}" / "accepted.json"
        prior = checked(anchor, previous)
        chain.append((anchor, previous))
        require(prior["state"] == "ACCEPTED" and prior["segment"] == start-1,
                "missing prior acceptance")
        for number, spec in enumerate(config["segments"], start):
            folder = root / "segments" / f"segment_{number:02d}"
            approved = root / "acceptance" / f"{number:02d}" / "accepted.json"
            require(folder.resolve(strict=True) == folder, "redirected segment")
            require(spec["segment"] == number and sha(plan) == digest, "plan changed")
            def validate_inputs():
                require(sha(plan) == digest and sha(root / "selection.json") == config["selection"],
                        "late plan change")
                require(sha(folder / "roster/freeze.json") == spec["freeze"], "freeze changed")
                for stage, entry in spec["scripts"].items():
                    require(stage in ("production", "quality", "finalize", "review")
                            and (root / entry["path"]).resolve(strict=True) == folder / (stage + ".py")
                            and sha(folder / (stage + ".py")) == entry["sha256"], "stage source changed")
                require(all(sha(path) == pin for path, pin in chain), "predecessor changed")

            validate_inputs()
            permit_file = folder / "permit.json"
            if not permit_file.exists():
                require(not (folder / "actual").exists() and not approved.exists(), "existing work lost permit")
                require(sha(folder / "production.py") == spec["scripts"]["production"]["sha256"],
                        "production command changed")
                if (root / "pause.request").exists() or (folder / "issue.json").exists():
                    return {"state": "PAUSED", "segment": number}
                durable_json(permit_file, dict(segment=number, selection=config["selection"],
                             acceptance_sha=previous, acceptance=str(chain[-1][0]),
                             freeze=spec["freeze"], code=sha(folder / "production.py")))
            permit = json.loads(permit_file.read_bytes())
            require(permit["acceptance_sha"] == previous and permit["segment"] == number
                    and permit["freeze"] == spec["freeze"]
                    and permit["selection"] == config["selection"]
                    and permit["code"] == sha(folder / "production.py"), "invalid dispatch permit")
            for operation, output in (("production", "compute_done.json"),
                                      ("quality", "audit_summary.json"),
                                      ("finalize", "performance.json")):
                if (root / "pause.request").exists() or (folder / "issue.json").exists():
                    return {"state": "PAUSED", "segment": number}
                target = folder / output
                if not target.is_file():
                    require(not approved.exists(), "accepted segment lost evidence")
                    validate_inputs()
                    if "release" in config and operation in ("production", "quality"):
                        prepare_stage_paths(root, folder, config["release"])
                    run_stage(root, spec, operation, digest, lease, previous)
                    validate_inputs()
                    require(target.is_file(), "stage output missing")
                if operation == "production":
                    end = json.loads(target.read_bytes())
                    require(end["state"] == "ARCHIVED" and end["failed"] == 0 and end["rc"] == 0
                            and end["archive_count"] == end["windows"], "unfinished window")
            if (root / "pause.request").exists() or (folder / "issue.json").exists():
                return {"state": "PAUSED", "segment": number}
            # Only a separately registered review process can produce an acceptance.
            if not approved.exists() and "review" in spec["scripts"]:
                validate_inputs()
                run_stage(root, spec, "review", digest, lease, previous)
            validate_inputs()
            if not approved.exists():
                return {"state": "REVIEW_REQUIRED", "segment": number}
            current = sha(approved)
            segment_summary(root, number, current, previous)
            validate_inputs()
            require(sha(approved) == current, "acceptance changed during validation")
            if (root / "pause.request").exists() or (folder / "issue.json").exists():
                return {"state": "PAUSED", "segment": number}
            chain.append((approved, current))
            previous = current
        return {"state": "ACCEPTED", "segment": number, "last_acceptance": previous}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("plan", type=Path)
    parser.add_argument("digest")
    args = parser.parse_args()
    print(json.dumps(advance(args.root, args.plan, args.digest)))


if __name__ == "__main__":
    main()
