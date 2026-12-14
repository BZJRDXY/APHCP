"""Run a bounded window of partitions from a frozen Apo roster."""
import argparse
from collections import Counter
from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
from time import monotonic

from apo_batch_release import continuation_plan
from apo_c_pilot import now, read_json, sha
from apo_c_site_run import writer_lock
from apo_c_use_decisions import current_consumer
from apo_c_worker_budget import binding, metadata_binding
from holo_archive_runtime import durable_json


def invoke(launcher, operation, part, log, **kwargs):
    return subprocess.run(
        ["bash", str(launcher), operation, part], stderr=log,
        check=True, text=True, **kwargs,
    )


def run_window(launcher, run, part, log, freeze, *, queue_lock=None):
    pointer = run / "current_consumption.json"
    began = monotonic()
    inherited = {"pass_fds": (queue_lock,)} if queue_lock is not None and os.name == "posix" else {}
    invoke(launcher, "check", part, log, stdout=log, **inherited)
    if not pointer.is_file():
        invoke(launcher, "run", part, log, stdout=log, **inherited)
    registered = read_json(run / "dispatch_registration.json")
    if (registered["freeze_sha256"] != sha(freeze)
            or registered["policy_source_sha256"] != sha(Path(os.environ["APO_POLICY"]))):
        raise ValueError("completed partition belongs to another freeze or source policy")
    pointer_sha = sha(pointer)
    index = json.loads(invoke(launcher, "consume", part, log, stdout=subprocess.PIPE, **inherited).stdout)
    target, _ = current_consumer(run)
    ledger = read_json(target / "site_outcomes.json")
    if pointer_sha != sha(pointer) or index != read_json(target / "qualified_index.json"):
        raise ValueError("actual consumer results differ from the sealed qualification")
    roster = read_json(freeze.parent / (part + ".json"))
    expected = {row["id"] for row in roster}
    if (len(expected) != len(roster) or len(index["sites"]) != len(expected)
            or len(ledger) != len(expected) or {x["system_id"] for x in ledger} != expected
            or {x["system_id"] for x in index["sites"]} != expected):
        raise ValueError("qualification ledger differs from the frozen roster")
    plan = target / "continuation_plan.json"
    if plan.is_file() and read_json(plan) != continuation_plan(
        ledger, sha(run / "dispatch_closeout.json"), sha(target / "site_outcomes.json"),
    ):
        raise ValueError("published continuation plan differs from the sealed ledger")
    followup = sha(plan) if plan.is_file() else None
    return dict(
        state="SEALED", pointer_sha256=pointer_sha, sites=len(ledger), continuation_plan_sha256=followup,
        firsts=sum(bool(x["first"]) for x in index["sites"]),
        pairs=sum(x["qualified_pairs"] for x in index["sites"]),
        copies=sum(x["qualified_copies"] for x in index["sites"]),
        site_states=dict(Counter(x["state"] for x in ledger)),
        continuation=dict(Counter(k for row in ledger for k in row.get("continuation", ()))),
        window_allocated_bytes=window_disk_bytes(run),
        elapsed_s=round(monotonic()-began, 2),
    )


def window_disk_bytes(root):
    """Count current-window allocated files once and leave shared pools outside."""
    seen = set()
    total = 0
    for folder, _, files in os.walk(root, followlinks=False):
        for name in files:
            p = Path(folder) / name
            status = p.lstat()
            key = (status.st_dev, status.st_ino)
            if p.is_symlink() or key in seen:
                continue
            seen.add(key)
            total += getattr(status, "st_blocks", (status.st_size + 511) // 512) * 512
    return total


def free_space(path):
    resolved = path.resolve()
    while not resolved.exists():
        resolved = resolved.parent
    return shutil.disk_usage(resolved).free


def has_window_memory(active):
    """Allow one more window only with space for peak growth of the current wave."""
    try:
        lines = Path("/proc/meminfo").read_text().splitlines()
        available = next(int(line.split()[1]) * 1024 for line in lines if line.startswith("MemAvailable:"))
        limit = Path("/sys/fs/cgroup/memory.max")
        if limit.is_file():
            value = limit.read_text().strip()
            if value != "max":
                current = int(limit.with_name("memory.current").read_text())
                available = min(available, int(value) - current)
    except (OSError, ValueError, StopIteration, IndexError):
        return False
    return available >= (12 + 30 * (active + 1)) * 1024**3


def qualification_layout(path, freeze_sha, parts):
    plan = read_json(path)
    layout = plan["windows"]
    limits = plan["preapproved"]
    if (plan["freeze_sha256"] != freeze_sha or set(layout) != {Path(p).stem for p in parts}
            or set(limits) != {v["group"] for v in layout.values()}):
        raise ValueError("qualification plan differs from frozen roster")
    order = Counter()
    for name in sorted(layout):
        row = layout[name]
        group = row["group"]
        order[group] += 1
        if (not re.fullmatch("[a-z][a-z0-9_]*", group)
                or type(limits[group]) is not int or limits[group] < 0
                or type(row["ordinal"]) is not int or row["ordinal"] != order[group]):
            raise ValueError("invalid qualification group order or limit")
    return layout, limits


def independent_scope(root, freeze_sha, row, limits):
    """Do not turn a missing review, stale receipt or an empty audit into a pass."""
    group = row["group"]
    if row["ordinal"] <= limits[group]:
        return {"state": "PREAPPROVED"}
    try:
        source = root / "qualification" / (group + ".json")
        if source.resolve() != source:
            raise ValueError("redirected qualification")
        stamp = sha(source)
        gate = read_json(source)
        if (gate["state"] != "INDEPENDENT_PASS" or gate["group"] != group
                or gate["freeze_sha256"] != freeze_sha or not gate["evidence_sha256"]
                or type(gate["allow_through_window"]) is not int
                or gate["allow_through_window"] < row["ordinal"]):
            raise ValueError("missing or out-of-scope independent approval")
        for name, expected in gate["evidence_sha256"].items():
            path = (root / name).resolve(strict=True)
            if not path.is_relative_to(root) or not path.is_file() or sha(path) != expected:
                raise ValueError("independent evidence mismatch")
        if stamp != sha(source):
            raise ValueError("approval changed during verification")
        return {"state": "APPROVED", "sha256": stamp}
    except (OSError, ValueError, KeyError, TypeError, AttributeError, RuntimeError) as error:
        return {"state": "AWAITING_QUALIFICATION", "reason": str(error)}


def run_queue(launcher, freeze, runs, maximum, reserve_bytes=0, *, active_windows=1,
              qualification_plan=None, archive_sealed=False):
    if not 1 <= active_windows <= 8:
        raise ValueError("use one to eight active windows")
    if active_windows > 1 and (binding() is None or metadata_binding() is None):
        raise ValueError("parallel windows require shared CPU and metadata budgets")
    if active_windows > 4 and os.getenv("APO_SHARE_COMPLETE_POOL") != "1":
        raise ValueError("expanded dispatch requires shared coordinate slots")
    manifest = read_json(freeze)
    parts = sorted(manifest["files"])
    if not parts or any(not re.fullmatch(r"part_[0-9]{6}\.json", p) for p in parts):
        raise ValueError("queue requires a numbered batch freeze")
    state = runs / "queue"
    with writer_lock(state / ".writer.lock") as lease:
        registration = state / "registration.json"
        env_names = ("APO_POLICY", "APO_POOL", "APO_CACHE", "APO_CACHE_BEFORE",
                     "APO_CANDIDATE_LIMIT", "APO_COLD_LIMIT", "APO_DISPATCH_SECONDS",
                     "APO_SCREEN_WORKERS", "APO_COMPLETE_CANDIDATE_SECONDS", "APO_GZIP_ASSEMBLIES",
                     "APO_SHARE_COMPLETE_POOL", "APO_SHARED_ASSEMBLIES", "APO_HOLO_ROLES_SHA256",
                     "APO_HOLO_SCOPES_SHA256", "APO_PIPELINED_COMPLEX", "APO_YIELD_DOWNLOAD_RETRY",
                     "APO_COMPRESS_SCREEN_EVIDENCE", "APO_SCALE_CONTRACT",
                     "APO_ARCHIVED_CHAIN_INDEX", "APO_ARCHIVED_CHAIN_INDEX_SHA256",
                     "APO_CPU_BUDGET_ROOT", "APO_CPU_TASK_LIMIT", "APO_METADATA_BUDGET_ROOT",
                     "APO_METADATA_REQUEST_LIMIT", "APO_ORDINARY_READBACK_WORKERS",
                     "APO_ORDINARY_REVIEW_WORKERS", "APO_ORDINARY_PREFETCH", "APO_REVIEW_DEPOSITED_REGISTER",
                     "APO_COMPLEX_REVIEW_WORKERS", "APO_OVERLAP_BRANCHES",
                     "APO_TARGET_CCD", "APO_TARGET_CCD_SHA256", "APO_REVIEW_THREE_ANCHOR_NEIGHBOR")
        options = dict(freeze_sha256=sha(freeze), launcher=str(launcher),
                       launcher_sha256=sha(launcher), code_sha256=sha(Path(__file__)),
                       active_windows=active_windows,
                       policy_sha256=sha(Path(os.environ["APO_POLICY"])),
                       environment={k: os.getenv(k) for k in env_names})
        if os.getenv("APO_REVIEW_SPATIAL_INDEX", "0") != "0":
            options["environment"]["APO_REVIEW_SPATIAL_INDEX"] = os.environ["APO_REVIEW_SPATIAL_INDEX"]
        if os.getenv("APO_REVIEW_BUNDLE_SHA256"):
            options["environment"]["APO_REVIEW_BUNDLE_SHA256"] = os.environ["APO_REVIEW_BUNDLE_SHA256"]
        if os.getenv("APO_ASSEMBLY_RETRY_SECONDS", "0") != "0":
            options["environment"]["APO_ASSEMBLY_RETRY_SECONDS"] = os.environ["APO_ASSEMBLY_RETRY_SECONDS"]
        if qualification_plan is not None:
            (state / "scope").mkdir(exist_ok=True)
            plan = qualification_plan.resolve(strict=True)
            options["qualification_plan"] = [str(plan), sha(plan)]
            layout, limits = qualification_layout(plan, options["freeze_sha256"], parts)
            if sha(plan) != options["qualification_plan"][1]:
                raise ValueError("qualification plan changed while reading")
        if archive_sealed:
            (state / "archive").mkdir(exist_ok=True)
            options["archive_sealed"] = sha(Path(__file__).with_name("apo_archive_window.py"))
        if registration.is_file():
            if read_json(registration) != options:
                raise ValueError("queue input, launcher or environment changed")
        else:
            durable_json(registration, options)
        def work(part):
            with (state / (part + ".log")).open("a", encoding="utf-8") as log:
                log.write(f"\n--- {now()} {part} ---\n")
                log.flush()
                try:
                    return run_window(launcher, runs / part, part, log, freeze, queue_lock=lease)
                except (OSError, ValueError, KeyError, RuntimeError, subprocess.CalledProcessError) as error:
                    return dict(state="NEEDS_ATTENTION", error=str(error))

        attempted = Counter()
        pending = {}

        def collect_one_wave():
            done, _ = wait(pending, return_when=FIRST_COMPLETED)
            for job in done:
                result = job.result()
                durable_json(pending.pop(job), dict(result, updated_utc=now()))
                attempted["sealed" if result["state"] == "SEALED" else "needs_attention"] += 1

        blocked = {}
        ready_for_archive = []
        with ThreadPoolExecutor(max_workers=active_windows) as pool:
            for name in parts:
                part = Path(name).stem
                destination = state / (part + ".json")
                previous = read_json(destination) if destination.is_file() else None
                pointer = runs / part / "current_consumption.json"
                if previous and previous["state"] == "SEALED" and pointer.is_file() and (
                        previous["pointer_sha256"] == sha(pointer)):
                    attempted["reused"] += 1
                    ready_for_archive.append(part)
                    continue
                if len(pending) == active_windows:
                    collect_one_wave()
                if attempted["started"] >= maximum or (state / "pause.request").exists():
                    break
                if active_windows > 4:
                    while pending and not has_window_memory(len(pending)):
                        collect_one_wave()
                    if not has_window_memory(len(pending)):
                        durable_json(state / "memory_pause.json", dict(next_part=part, updated_utc=now()))
                        attempted["memory_paused"] += 1
                        break
                    if (state / "pause.request").exists():
                        break
                if reserve_bytes:
                    available = {str(path): free_space(path) for path in (runs, Path(os.environ["APO_POOL"]))}
                    if min(available.values()) < reserve_bytes:
                        durable_json(state / "space_pause.json", dict(
                            next_part=part, free_bytes=available, reserve_bytes=reserve_bytes, updated_utc=now()))
                        attempted["space_paused"] += 1
                        break
                if qualification_plan is not None:
                    gate = independent_scope(plan.parent, options["freeze_sha256"], layout[part], limits)
                    durable_json(state / "scope" / (part + ".json"), dict(gate, checked_utc=now()))
                    if gate["state"] == "AWAITING_QUALIFICATION":
                        blocked[part] = gate["reason"]
                        attempted["awaiting_qualification"] += 1
                        continue
                pending[pool.submit(work, part)] = destination
                ready_for_archive.append(part)
                attempted["started"] += 1
            while pending:
                collect_one_wave()
        if qualification_plan is not None:
            durable_json(state / "qualification_pending.json", dict(held=blocked, updated_utc=now()))
        if archive_sealed:
            # Cold work starts only after the compute pool drains. A failed
            # archive cannot demote a published result or start another search.
            from apo_archive_window import archive_window
            for part in ready_for_archive:
                if (state / "pause.request").exists() or free_space(runs) < reserve_bytes:
                    attempted["archive_paused"] += 1
                    break
                if read_json(state / (part + ".json"))["state"] != "SEALED":
                    continue
                try:
                    result = archive_window(runs, part)
                except Exception as error:
                    result = dict(state="ARCHIVE_NEEDS_ATTENTION", error=repr(error))
                    attempted["archive_errors"] += 1
                durable_json(state / "archive" / (part + ".json"), result)
        return dict(windows=len(parts), **attempted)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("launcher", type=Path)
    parser.add_argument("--max-windows", required=True, type=int)
    parser.add_argument("--qualification-plan", type=Path,
                        help="pin group windows and independently approved dispatch limits")
    parser.add_argument("--archive-sealed", action="store_true",
                        help="verify and archive transport evidence after draining compute")
    parser.add_argument("--active-windows", type=int, choices=range(1, 9), default=1)
    parser.add_argument("--reserve-gib", type=int, default=0,
                        help="pause before a new window if the Run or pool filesystem falls below this reserve")
    args = parser.parse_args()
    if args.max_windows < 1 or args.reserve_gib < 0:
        parser.error("--max-windows must be positive and --reserve-gib must be nonnegative")
    freeze = Path(os.environ["APO_FREEZE"]).resolve(strict=True)
    runs = Path(os.environ["APO_RUNS"]).resolve()
    result = run_queue(args.launcher.resolve(strict=True), freeze, runs, args.max_windows,
                       args.reserve_gib * (1024 ** 3), active_windows=args.active_windows,
                       qualification_plan=args.qualification_plan, archive_sealed=args.archive_sealed)
    print(json.dumps(result, sort_keys=True))
    if any(result.get(k) for k in ("needs_attention", "space_paused", "memory_paused",
                                  "archive_errors", "archive_paused")):
        return 1
    return 3 if result.get("awaiting_qualification") else 0


if __name__ == "__main__":
    raise SystemExit(main())
