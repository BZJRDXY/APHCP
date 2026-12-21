"""Pinned, read-only sources and parallel byte verification for the candidate index."""
import argparse
import hashlib
import json
import os
import sqlite3
import time
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from itertools import islice
from pathlib import Path


def require(test, message):
    if not test:
        raise ValueError(message)


def readonly(path):
    path = Path(path).absolute()
    require(not any(Path(str(path) + ext).exists() for ext in ("-wal", "-journal")),
            f"Expected a sealed SQLite database: {path}")
    conn = sqlite3.connect(path.as_uri() + "?mode=ro&immutable=1", uri=True)
    conn.execute("pragma query_only=on")
    conn.execute("pragma mmap_size=8589934592")
    return conn


def digest(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        before = os.fstat(f.fileno())
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
        for st in (os.fstat(f.fileno()), os.stat(path)):
            require(all(getattr(st, k) == getattr(before, k)
                        for k in ("st_ino", "st_dev", "st_size", "st_mtime_ns")),
                    f"File changed during read: {path}")
    return h.hexdigest(), before.st_size


def checked(path, sha):
    actual, size = digest(path)
    require(actual == sha, f"SHA-256 mismatch: {path}")
    return size


def dump(path, obj):
    tmp = path.with_name(path.name + f".{os.getpid()}.tmp")
    with tmp.open("x", encoding="utf-8") as f:
        json.dump(obj, f, sort_keys=True, indent=2, ensure_ascii=False)
        f.flush()
        os.fsync(f.fileno())
    os.replace(tmp, path)


def inputs(root, expected):
    report = root / "final_closeout.json"
    checked(report, expected)
    final = json.loads(report.read_bytes())
    require(final["state"] == "ACCEPTED" and final["index_readback"]
            and final["unresolved_dependencies"] == 0, "Closeout not accepted")
    handoff = root / "cloud_closeout/handoff/restore_index.json"
    checked(handoff, final["restore_index_sha256"])
    idx = json.loads(handoff.read_bytes())
    for k in ("sites", "pairs", "copies", "structural_firsts"):
        require(idx[k] == final["firsts" if k == "structural_firsts" else k], k)
    return idx


def check_asset(item):
    path, sha, kind = item
    try:
        return kind, checked(path, sha), None
    except (OSError, ValueError) as exc:
        return kind, 0, [path, str(exc)]


def verify_assets(idx, output, jobs):
    """Scan every non-receipt path. Pair receipts are read during projection."""
    start = time.monotonic()
    cat = idx["catalog"]
    checked(cat["path"], cat["sha256"])
    conn = readonly(cat["path"])
    amounts, counts, errors = Counter(), Counter(), []
    n = 0
    rows = conn.execute("select path,sha256,kind from files where kind!='PAIR_RECEIPT' order by path")
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        while batch := list(islice(rows, 4096)):
            for kind, size, error in pool.map(check_asset, batch):
                counts[kind] += 1
                amounts[kind] += size
                if error:
                    errors.append(error)
            n += len(batch)
            print(n, sum(amounts.values()), len(errors), round(time.monotonic() - start), flush=True)
    conn.close()
    checked(cat["path"], cat["sha256"])
    require(n + idx["pairs"] == cat["paths"], "Unexpected catalog counts")
    dump(output, dict(counts=counts, bytes=amounts, errors=errors, catalog=cat["sha256"],
                      elapsed_s=round(time.monotonic() - start, 3), finished=time.time()))
    require(not errors, f"{len(errors)} unreadable or changed assets")


def source_args(parser):
    parser.add_argument("--root", required=True, type=Path)
    parser.add_argument("--closeout-sha", required=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    source_args(parser)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=8)
    args = parser.parse_args()
    require(not args.output.exists(), "Choose a new asset report path")
    verify_assets(inputs(args.root, args.closeout_sha), args.output, args.workers)
