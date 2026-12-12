"""Archive sealed, non-serving Apo transport records with a verifiable restore path."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import stat
import tempfile
from time import monotonic
from zipfile import ZIP_DEFLATED, ZipFile

from apo_batch_release import consume_available, sealed, summary
from apo_c_pilot import read_json, sha
from apo_c_site_run import writer_lock
from holo_archive_runtime import durable_json, sync_path

AREAS = ("http", "cost_history", "complete_search/revision")


def member_path(root, name):
    relative = Path(name)
    if relative.is_absolute() or ".." in relative.parts or len(relative.parts) < 3:
        raise ValueError("invalid archive member")
    branch = relative.parts[0]
    if branch not in ("ordinary", "complex") or not any(
            relative.is_relative_to(branch, area) for area in AREAS):
        raise ValueError("member outside the transport evidence directories")
    path = root / relative
    if path.resolve() != path or path.suffix not in (".json", ".jsonl", ".gz"):
        raise ValueError("unsafe archive member path")
    return path


def fingerprint(path):
    info = path.lstat()
    if (not stat.S_ISREG(info.st_mode) or info.st_nlink != 1
            or (hasattr(os, "getuid") and info.st_uid != os.getuid())):
        raise ValueError("member is not a private regular file")
    return dict(size=info.st_size, mtime_ns=info.st_mtime_ns, mode=stat.S_IMODE(info.st_mode),
                blocks=getattr(info, "st_blocks", (info.st_size + 511) // 512) * 512, sha256=sha(path))


def sources(window):
    protected = set()
    for branch in (window, window / "ordinary", window / "complex"):
        for name in ("dispatch_registration.json", "dispatch_closeout.json"):
            recipe = branch / name
            if recipe.is_file():
                doc = read_json(recipe)
                for field in ("inputs", "files"):
                    protected.update((branch / path).resolve() for path in doc.get(field, {}))
    for branch in ("ordinary", "complex"):
        for area in AREAS:
            folder = window / branch / area
            if not folder.is_dir() or folder.resolve() != folder:
                continue
            for path in sorted(folder.rglob("*")):
                if (path.is_file() and not path.is_symlink() and path.suffix in (".json", ".jsonl", ".gz")
                        and path not in protected and path.stat().st_nlink == 1):
                    yield member_path(window, str(path.relative_to(window)))


def verify_bundle(folder, expected):
    index = folder / "members.json"
    archive = folder / "support.zip"
    if sha(index) != expected["index_sha256"] or sha(archive) != expected["archive_sha256"]:
        raise ValueError("archive or member index fingerprint mismatch")
    rows = read_json(index)
    if not rows:
        raise ValueError("archive contains no evidence")
    with ZipFile(archive) as z:
        if len(z.infolist()) != len(rows) or set(z.namelist()) != set(rows):
            raise ValueError("archive membership changed")
        for name, record in rows.items():
            member_path(folder, name)
            if z.getinfo(name).file_size != record["size"]:
                raise ValueError("member size differs")
            h = hashlib.sha256()
            with z.open(name) as src:
                for block in iter(lambda: src.read(1024 * 1024), b""):
                    h.update(block)
            if h.hexdigest() != record["sha256"]:
                raise ValueError("archived member checksum mismatch")
    return rows


def restore(folder, root, expected, selection=None):
    rows = verify_bundle(folder, expected)
    names = set(rows) if selection is None else set(selection)
    if not names <= rows.keys():
        raise ValueError("unknown restore member")
    with ZipFile(folder / "support.zip") as z:
        for name in sorted(names):
            target = member_path(root, name)
            record = rows[name]
            if target.exists():
                if sha(target) != record["sha256"]:
                    raise ValueError("restore would overwrite a changed original")
                continue
            target.parent.mkdir(parents=True, exist_ok=True)
            with tempfile.TemporaryDirectory(dir=target.parent) as tmp:
                staging = Path(tmp) / "restored"
                with z.open(name) as src, staging.open("xb") as dest:
                    shutil.copyfileobj(src, dest)
                    dest.flush()
                    os.fsync(dest.fileno())
                if sha(staging) != record["sha256"]:
                    raise ValueError("restore checksum mismatch")
                os.chmod(staging, record["mode"])
                os.utime(staging, ns=(record["mtime_ns"], record["mtime_ns"]))
                os.link(staging, target)
                sync_path(target.parent)
    return len(names)


def reopen(window, receipt):
    pointer = window / "current_consumption.json"
    if receipt["state"] != "SEALED" or sha(pointer) != receipt["pointer_sha256"]:
        raise ValueError("window has no matching sealed pointer")
    sealed(window)
    for branch in ("ordinary", "complex"):
        if (window / branch / "dispatch_closeout.json").is_file():
            sealed(window / branch)
    result = consume_available(window)
    index = result["result"]
    if (result["state"] != "SEALED" or sha(pointer) != receipt["pointer_sha256"]
            or summary(index) != {k: receipt[k] for k in ("sites", "firsts", "pairs", "copies")}):
        raise ValueError("sealed consumption changed")
    return hashlib.sha256(json.dumps(index, sort_keys=True).encode()).hexdigest()


def archive_window(runs, part):
    if not re.fullmatch(r"part_[0-9]{6}", part):
        raise ValueError("invalid window name")
    runs = runs.resolve(strict=True)
    window = runs / part
    folder = runs / "archives" / part
    if window.resolve(strict=True) != window or folder.resolve() != folder:
        raise ValueError("window or archive points outside the Run")
    receipt = read_json(runs / "queue" / (part + ".json"))
    start = monotonic()
    with writer_lock(window / ".mixed-writer.lock"), writer_lock(window / ".release.lock"):
        before = reopen(window, receipt)
        if (folder / "complete.json").is_file():
            result = read_json(folder / "complete.json")
            if result["consumer"] != before:
                raise ValueError("archived consumer no longer matches")
            verify_bundle(folder, result)
            return result
        folder.mkdir(parents=True, exist_ok=True)
        prepared = folder / "prepared.json"
        if not prepared.exists():
            with tempfile.TemporaryDirectory(dir=folder) as tmp:
                bundle = Path(tmp) / "support.zip"
                rows = {}
                with ZipFile(bundle, "x", compression=ZIP_DEFLATED, compresslevel=3) as z:
                    for path in sources(window):
                        name = str(path.relative_to(window))
                        rows[name] = fingerprint(path)
                        z.write(path, name, compresslevel=3)
                if not rows:
                    return dict(state="NO_COLD_MEMBERS", consumer=before)
                sync_path(bundle)
                os.replace(bundle, folder / bundle.name)
            durable_json(folder / "members.json", rows, compact=True)
            durable_json(prepared, dict(consumer=before, pointer_sha256=receipt["pointer_sha256"],
                                       index_sha256=sha(folder / "members.json"),
                                       archive_sha256=sha(folder / "support.zip")))
        plan = read_json(prepared)
        if plan["consumer"] != before or plan["pointer_sha256"] != receipt["pointer_sha256"]:
            raise ValueError("archive transaction belongs to a different release")
        rows = verify_bundle(folder, plan)
        quarantine = folder / "quarantine"
        quarantine.mkdir(exist_ok=True)
        if quarantine.resolve() != quarantine:
            raise ValueError("invalid quarantine path")
        with tempfile.TemporaryDirectory(dir=folder) as tmp:
            sample = {min(rows), max(rows), max(rows, key=lambda name: rows[name]["size"])}
            restore(folder, Path(tmp), plan, sample)
        confirmed = folder / "verified.json"
        if not confirmed.exists():
            try:
                for name, record in rows.items():
                    src = member_path(window, name)
                    dest = member_path(quarantine, name)
                    if dest.exists():
                        if src.exists() or fingerprint(dest) != record:
                            raise ValueError("interrupted archive has conflicting evidence")
                        continue
                    if fingerprint(src) != record:
                        raise ValueError("file changed after archive preparation")
                    dest.parent.mkdir(parents=True, exist_ok=True)
                    os.rename(src, dest)
                if reopen(window, receipt) != before:
                    raise ValueError("post-archive consumption changed")
                durable_json(confirmed, plan)
            except BaseException:
                for name, record in rows.items():
                    src = member_path(quarantine, name)
                    dest = member_path(window, name)
                    if src.exists() and not dest.exists() and fingerprint(src) == record:
                        os.rename(src, dest)
                raise
        if read_json(confirmed) != plan:
            raise ValueError("unverified archive transaction")
        for name, record in rows.items():
            path = member_path(quarantine, name)
            if path.exists():
                if fingerprint(path) != record:
                    raise ValueError("quarantined evidence changed")
                path.unlink()
        size = sum(getattr(p.stat(), "st_blocks", (p.stat().st_size + 511) // 512) * 512
                   for p in folder.iterdir() if p.is_file())
        result = dict(plan, state="ARCHIVED_AND_REOPENED", members=len(rows),
                      input_allocated=sum(x["blocks"] for x in rows.values()),
                      package_allocated=size, seconds=round(monotonic() - start, 3))
        durable_json(folder / "complete.json", result)
        return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("runs", type=Path)
    parser.add_argument("window")
    parser.add_argument("--restore-to", type=Path)
    args = parser.parse_args()
    if args.restore_to:
        if not re.fullmatch(r"part_[0-9]{6}", args.window):
            parser.error("invalid window name")
        location = args.runs.resolve(strict=True) / "archives" / args.window
        args.restore_to.mkdir(parents=True, exist_ok=True)
        print(restore(location, args.restore_to.resolve(strict=True), read_json(location / "complete.json")))
    else:
        print(json.dumps(archive_window(args.runs, args.window), sort_keys=True))
