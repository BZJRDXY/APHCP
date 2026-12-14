"""Independently review frozen ordinary batches and open approved copies for downstream use."""

import argparse
import multiprocessing as mp
from concurrent.futures import ProcessPoolExecutor
import hashlib
import importlib.util
import json
import os
import re
import sqlite3
import sys
import tempfile
import time
import zlib
from apo_screen_holds import ACTIONS, annotated_site
from contextlib import closing
from pathlib import Path

from apo_c_pilot import read_json, sha
from apo_c_site_run import writer_lock
from apo_c_use_decisions import (
    apo_key,
    controlled_locator,
    current_consumer,
    current_decisions,
    current_index,
    holo_key,
    readback_pending,
)
from holo_archive_runtime import durable_json


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def freeze(source, catalog, target):
    """Stream Holo-only JSONL in input order; the completed directory appears atomically."""
    require(not target.exists(), "choose a new freeze directory")
    target.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=target.parent) as temp:
        stage = Path(temp) / "freeze"
        stage.mkdir()
        info = catalog.stat()
        files, pending = {}, []

        def flush():
            name = f"part_{len(files) + 1:06}.json"
            require(
                len(files) < 999999, "batch number exceeds the supported manifest range"
            )
            durable_json(stage / name, pending)
            files[name] = sha(stage / name)
            pending.clear()

        with (
            closing(sqlite3.connect(Path(temp) / "ids.sqlite")) as db,
            closing(sqlite3.connect(catalog.resolve().as_uri() + '?mode=ro', uri=True)) as registry,
            source.open("rb") as stream,
        ):
            db.execute("CREATE TABLE sites(id TEXT PRIMARY KEY)")
            source_digest = hashlib.sha256()
            for number, line in enumerate(stream, 1):
                source_digest.update(line)
                if not line.strip():
                    continue
                row = json.loads(line) if not line.strip().startswith(b'holo:') else line.decode().strip()
                if isinstance(row, str) or (isinstance(row, dict) and set(row) in ({'id'}, {'system_id'})):
                    sid = row if isinstance(row, str) else next(iter(row.values()))
                    found = registry.execute("SELECT pdb_id,status,output_uri,error_message FROM run_item WHERE object_id=? "
                        "AND stage='STRUCTURE_OBSERVATION' ORDER BY updated_at DESC,run_id DESC LIMIT 1", (sid,)).fetchone()
                    require(found and found[2], f'System lacks a current observation at line {number}: {sid}')
                    record = json.loads(found[3])
                    row = dict(id=sid, pdb=found[0], holo_status=found[1], system_uri=found[2], qc=record['qc'],
                               source_uri=record['files']['source_mmcif']['path'], identity=record['identity'])
                sid = row["id"]
                require(
                    isinstance(sid, str)
                    and len(sid.split(":")) == 3
                    and sid.split(":")[:2] == ["holo", row["pdb"]]
                    and all(p.isalnum() for p in sid.split(":"))
                    and row["identity"]["pdb_id"] == row["pdb"]
                    and row.get("source_uri")
                    and row.get("system_uri"),
                    f"invalid Holo identity at line {number}",
                )
                db.execute("INSERT INTO sites VALUES (?)", (sid,))
                pending.append(row)
                if len(pending) == 100:
                    flush()
            if pending:
                flush()
        require(bool(files), "empty roster")
        after = catalog.stat()
        require((info.st_size,info.st_mtime_ns)==(after.st_size,after.st_mtime_ns), 'catalog changed during freeze')
        durable_json(
            stage / "freeze.json",
            dict(
                files=files,
                catalog=str(catalog.resolve()),
                catalog_size_bytes=info.st_size,
                catalog_mtime_ns=info.st_mtime_ns,
                source_sha256=source_digest.hexdigest(),
            ),
        )
        stage.rename(target)


def review_reader(policy):
    """Retain at most the last parsed pair. Recheck bytes and holds on every copy."""
    previous = None
    raw = records = None

    def read(path, sel):
        nonlocal previous, raw, records
        content = path.read_bytes()
        digest = hashlib.sha256(content).hexdigest()
        require(digest == sel["pair_sha256"], "pair receipt changed")
        key = (path, digest)
        if previous != key:
            raw = json.loads(content)
            records = policy.receipt(raw)["records"]
            previous = key
        require(not readback_pending(path, raw)
                and raw["system_id"] == sel["system_id"] and raw["pdb"] == sel["candidate"],
                "invalid source receipt")
        record, = [r for r in records if r["apo_observation"] == sel["copy"]]
        return record

    return read


def sealed(run):
    close = read_json(run / "dispatch_closeout.json")
    require(close["screen"]["state"] == "screened", "incomplete dispatch")
    for name, digest in close["files"].items():
        require(sha(run / name) == digest, f"seal changed: {name}")
    reg = read_json(run / "dispatch_registration.json")
    for name, digest in reg["inputs"].items():
        require(sha(run / name) == digest, f"registered input changed: {name}")
    samples = {v["id"]: v for v in read_json(run / "samples.json")}
    sites = {
        v["system_id"]: v
        for v in read_json(run / "dispatch_consumer_index.json")["sites"]
    }
    require(samples.keys() == sites.keys(), "roster and engineering index differ")
    return samples, sites


def selector(row):
    return {k: row[k] for k in ("system_id", "candidate", "copy", "pair_sha256")}


_ORDINARY_SCORER = None


def bundled_ordinary_scorer(scorer_file):
    binding = os.getenv("APO_REVIEW_BUNDLE_SHA256")
    if not binding:
        return scorer_file
    root = scorer_file.resolve(strict=True).parent.parent
    manifest = root / "review_bundle.json"
    require(sha(manifest) == binding, "review bundle manifest changed")
    entries = read_json(manifest)
    needed = {"ordinary.py", "training_fixed_review_v2.py", "independent_fixed_scope_v1.py",
              "review_delivered_observation.py", "full1471_20261203_v1/fixed_revision_scope_patch.py",
              scorer_file.resolve().relative_to(root).as_posix()}
    require(needed <= set(entries), "incomplete independent review bundle")
    for name, digest in entries.items():
        path = (root / name).resolve(strict=True)
        require(path.is_relative_to(root) and sha(path) == digest, "review module changed")
    return root / "ordinary.py"


def load_ordinary_scorer(scorer_file, expected_sha):
    require(sha(scorer_file) == expected_sha, "independent scorer fingerprint differs")
    scorer_file = bundled_ordinary_scorer(scorer_file)
    parent = str(scorer_file.resolve().parent)
    if parent not in sys.path:
        sys.path.insert(0, parent)
    spec = importlib.util.spec_from_file_location("aphcp_bound_review", scorer_file)
    scorer = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(scorer)
    return scorer


def ordinary_scorer_worker(parent_pid):
    from apo_c_site_fetch import exit_with_controller

    exit_with_controller(parent_pid)


def ordinary_verdict(scorer, job):
    from apo_c_worker_budget import cpu_lease

    subject, record, flags, key = job
    with cpu_lease():
        try:
            if os.getenv("APO_REVIEW_DEPOSITED_REGISTER", "0") == "1":
                from apo_independent_register import independently_score
                verdict = independently_score(scorer, subject, record, flags)
            else:
                verdict = scorer.decide(subject, record, flags)
        except (ValueError, KeyError, IndexError, ArithmeticError) as error:
            verdict = dict(status="unresolved_independent_measurement",
                           reason=f"{type(error).__name__}: {error}")
    return dict(key, verdict=verdict)


def ordinary_scorer_task(item):
    global _ORDINARY_SCORER
    scorer_file, expected_sha, jobs = item
    if _ORDINARY_SCORER is None:
        _ORDINARY_SCORER = load_ordinary_scorer(scorer_file, expected_sha)
    return [ordinary_verdict(_ORDINARY_SCORER, job) for job in jobs]


def ordinary_pair_jobs(path, samples, policy):
    content = path.read_bytes()
    raw = json.loads(content)
    if readback_pending(path, raw):
        return []
    sid, candidate = raw["system_id"], raw["pdb"]
    require(path.parent.parent.name == sid.replace(":", "_")
            and path.name == candidate + ".verified.json", "receipt path mismatch")
    sample = samples[sid]
    subject = dict(holo_identity=sample["identity"], source_mmcif=dict(
        path=sample["source_uri"], sha256=sample["identity"]["source_sha256"]))
    records = policy.receipt(raw)["records"]
    if records:
        require(sha(Path(sample["source_uri"])) == subject["source_mmcif"]["sha256"],
                "Holo original changed")
    digest = hashlib.sha256(content).hexdigest()
    jobs = []
    for rec in records:
        require(rec["holo_identity"] == sample["identity"] and rec["system_id"] == sid
                and rec["candidate"] == candidate, "record identity mismatch")
        require(sha(Path(rec["apo_original"]["path"])) == rec["apo_original"]["sha256"],
                "Apo original changed")
        flags = ["all_copies"]
        if rec.get("peripheral_surface_check_required"):
            flags.append("peripheral_surface")
        key = dict(system_id=sid, candidate=candidate, copy=rec["apo_observation"], pair_sha256=digest)
        jobs.append((subject, rec, flags, key))
    return jobs


def ordinary_cache_key(jobs, scorer_sha, policy_binding, release_sha):
    datum = dict(scorer_sha256=scorer_sha, release_sha256=release_sha,
                 deposited_register=os.getenv("APO_REVIEW_DEPOSITED_REGISTER", "0"),
                 policy=policy_binding, selectors=[job[3] for job in jobs])
    if bundle := os.getenv("APO_REVIEW_BUNDLE_SHA256"):
        datum["review_bundle"] = bundle
    return hashlib.sha256(json.dumps(datum, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def ordinary_release_digest():
    manifest = Path(__file__).resolve().parents[2] / "isolated_source_manifest.json"
    return sha(manifest) if manifest.is_file() else sha(Path(__file__))


def read_prefetched(cache, key, jobs):
    if not cache.is_file():
        return None
    try:
        with closing(sqlite3.connect(cache.as_uri() + "?mode=ro", uri=True)) as db:
            result = db.execute("SELECT compressed_json FROM reviews WHERE key=?", (key,)).fetchone()
        if result is None:
            return None
        rows = json.loads(zlib.decompress(result[0]))
        if [selector(r) for r in rows] == [job[3] for job in jobs] and all(
                isinstance(r["verdict"]["status"], str) for r in rows):
            return rows
    except (sqlite3.Error, OSError, ValueError, TypeError, KeyError, zlib.error):
        pass
    return None


def review_pool(workers):
    return ProcessPoolExecutor(max_workers=workers, mp_context=mp.get_context("spawn"),
                               initializer=ordinary_scorer_worker, initargs=(os.getpid(),))


def prefetch_review(run, scorer_file, expected_sha, workers):
    from apo_c_site_fetch import exit_with_controller

    exit_with_controller(os.getppid())
    require(1 <= workers <= 8, "invalid prefetch review budget")
    require(sha(scorer_file) == expected_sha, "independent scorer fingerprint differs")
    cache = run / "independent_prefetch.sqlite"
    release_sha = ordinary_release_digest()
    seen = set()
    with review_pool(workers) as pool, closing(sqlite3.connect(cache)) as db:
        db.execute("CREATE TABLE IF NOT EXISTS reviews (key TEXT PRIMARY KEY, compressed_json BLOB NOT NULL) WITHOUT ROWID")
        db.commit()
        while not (run / "dispatch_closeout.json").is_file():
            if not all((run / name).is_file() for name in (
                    "dispatch_registration.json", "dispatch_discovery.json", "online_policy.json")):
                time.sleep(0.25)
                continue
            samples = {v["id"]: v for v in read_json(run / "samples.json")}
            policy = current_decisions(run, required=True)
            ready = []
            for path in sorted(run.glob("by_site/*/deliveries/*.verified.json")):
                stamp = (path, path.stat().st_mtime_ns)
                if stamp in seen:
                    continue
                try:
                    jobs = ordinary_pair_jobs(path, samples, policy)
                except (FileNotFoundError, ValueError):
                    # The sealed review independently verifies final artifacts.
                    continue
                seen.add(stamp)
                if not jobs:
                    continue
                key = ordinary_cache_key(jobs, expected_sha, policy.binding, release_sha)
                if read_prefetched(cache, key, jobs) is None:
                    ready.append((key, (scorer_file, expected_sha, jobs)))
            with db:
                for key, rows in zip((q[0] for q in ready),
                                     pool.map(ordinary_scorer_task, (q[1] for q in ready), chunksize=1)):
                    payload = json.dumps(rows, default=lambda v: v.item(), allow_nan=False,
                                         separators=(",", ":")).encode("utf-8")
                    db.execute("INSERT OR REPLACE INTO reviews VALUES (?, ?)", (key, zlib.compress(payload, 1)))
            time.sleep(0.75)


def review(run, scorer_file, expected_sha, destination):
    started = time.monotonic()
    bundled_ordinary_scorer(scorer_file)
    workers = int(os.getenv("APO_ORDINARY_REVIEW_WORKERS", "1"))
    require(1 <= workers <= 16, "invalid ordinary review process budget")
    samples, sites = sealed(run)
    policy = current_decisions(run, required=True)
    groups, results, counts, pairs = [], [], dict.fromkeys(sites, 0), dict.fromkeys(sites, 0)
    use_cache = os.getenv("APO_ORDINARY_PREFETCH", "0") == "1"
    hits = 0
    release_sha = ordinary_release_digest() if use_cache else None
    for path in sorted(run.glob("by_site/*/deliveries/*.verified.json")):
        jobs = ordinary_pair_jobs(path, samples, policy)
        if jobs:
            sid = jobs[0][3]["system_id"]
            pairs[sid] += 1
            counts[sid] += len(jobs)
            cached = None
            if use_cache:
                key = ordinary_cache_key(jobs, expected_sha, policy.binding, release_sha)
                cached = read_prefetched(run / "independent_prefetch.sqlite", key, jobs)
            if cached is None:
                groups.append((len(results), jobs))
            else:
                hits += len(cached)
            results.append(cached)
    require(all((counts[k], pairs[k]) == (s["qualified_copies"], s["qualified_pairs"])
                for k, s in sites.items()), "copy inventory mismatch")
    require(sha(scorer_file) == expected_sha, "independent scorer fingerprint differs")
    if workers > 1 and len(groups) > 1:
        with review_pool(min(workers, len(groups))) as pool:
            work = ((scorer_file, expected_sha, jobs) for _, jobs in groups)
            for (i, _), rows in zip(groups, pool.map(ordinary_scorer_task, work, chunksize=1)):
                results[i] = rows
    elif groups:
        scorer = load_ordinary_scorer(scorer_file, expected_sha)
        for i, jobs in groups:
            results[i] = [ordinary_verdict(scorer, job) for job in jobs]
    results = [row for group in results for row in group]
    receipt = dict(
        schema=1,
        dispatch_sha256=sha(run / "dispatch_closeout.json"),
        scorer_sha256=expected_sha,
        records=results,
    )
    if bundle := os.getenv("APO_REVIEW_BUNDLE_SHA256"):
        bundled_ordinary_scorer(scorer_file)
        receipt["review_bundle_sha256"] = bundle
    # Independent numerical libraries return NumPy scalars.
    receipt = json.loads(
        json.dumps(receipt, default=lambda v: v.item(), allow_nan=False)
    )
    if destination.exists():
        require(
            read_json(destination) == receipt, "choose a new independent review output"
        )
    else:
        durable_json(destination, receipt)
    return dict(
        review_sha256=sha(destination),
        copies=len(results),
        prefetched_copies=hits,
        review_seconds=round(time.monotonic() - started, 2),
    )


def release(run, feedback, expected_sha, previous=None):
    with writer_lock(run / ".dispatch.lock"), writer_lock(run / ".release.lock"):
        samples, _ = sealed(run)
        require(sha(feedback) == expected_sha, "review fingerprint differs")
        data = read_json(feedback)
        require(
            data["schema"] == 1
            and data["dispatch_sha256"] == sha(run / "dispatch_closeout.json"),
            "foreign review",
        )
        pointer = run / "current_consumption.json"
        last = read_json(pointer) if pointer.exists() else {}
        if last.get("review_sha256") == expected_sha:
            view, policy = current_consumer(run)
            index = current_index(view, policy, require_independent=True)
            require(
                index == read_json(view / "qualified_index.json"),
                "published qualification changed",
            )
            return summary(index)
        require(
            (sha(pointer) if pointer.exists() else None) == previous,
            "current review changed; pin --previous-pointer for replacement",
        )
        doc = read_json(run / "use_decisions.json")
        base = current_decisions(run, required=True)
        positives = []
        seen = set()
        rules = list(doc["decisions"])
        select_record = review_reader(base)
        for row in data["records"]:
            sel = selector(row)
            key = json.dumps(sel, sort_keys=True)
            require(key not in seen, "duplicate independent selector")
            seen.add(key)
            sid, pdb = sel["system_id"], sel["candidate"]
            require(
                sid in samples and len(pdb) == 4 and pdb.isalnum(),
                "foreign observation",
            )
            path = (
                run
                / "by_site"
                / sid.replace(":", "_")
                / "deliveries"
                / (pdb + ".verified.json")
            )
            rec = select_record(path, sel)
            status = row["verdict"]["status"]
            if status == "credible_structural_empty_site":
                positives.append(sel)
            else:
                rules.append(
                    dict(
                        system_id=sid,
                        holo=holo_key(rec["holo_identity"]),
                        apo=apo_key(pdb, rec["apo_original"], sel["copy"]),
                        use="EMPTY_SITE_APO",
                        status="EXCLUDED"
                        if status.startswith("wrong_")
                        else "HOLD_INDEPENDENT_REVIEW",
                        reason=status,
                        effective_utc="1970-01-01T00:00:00+00:00",
                        evidence={"sha256": expected_sha},
                    )
                )
        require(
            len(seen)
            == sum(
                v["qualified_copies"]
                for v in read_json(run / "dispatch_consumer_index.json")["sites"]
            ),
            "incomplete review",
        )
        # The staging name is invisible to current_consumer until a complete view is ready.
        version = "ordinary-independent-" + expected_sha
        name = "current_consumption_v" + expected_sha
        final = run / name
        with tempfile.TemporaryDirectory(dir=run) as tmp:
            view = Path(tmp) / "view"
            view.mkdir()
            for leaf in ("by_site", "discovery_outcomes.json"):
                (view / leaf).symlink_to(run / leaf)
            durable_json(
                view / "use_decisions.json",
                dict(
                    doc,
                    version=version,
                    decisions=rules,
                    independent_apo_qualification=dict(
                        version=version,
                        review_sha256=expected_sha,
                        observations=positives,
                    ),
                ),
            )
            binding = dict(version=version, sha256=sha(view / "use_decisions.json"))
            durable_json(
                view / "run.json",
                dict(read_json(run / "run.json"), use_decisions=binding),
            )
            policy = current_decisions(view, expected=binding, required=True)
            index = current_index(view, policy, require_independent=True)
            require(
                index["sites"] == current_index(view, policy)["sites"]
                and summary(index)["copies"] == len(positives),
                "qualification readback differs",
            )
            for site in index["sites"]:
                if site["first"]:
                    site["first"]["receipt"] = str(
                        final / Path(site["first"]["receipt"]).relative_to(view)
                    )
            close = read_json(run / "dispatch_closeout.json")
            admissions = read_json(run / "holo_admission.json")["sites"]
            routes = read_json(run / "mixed_routes.json") if "mixed_routes.json" in close["files"] else {}
            reviewed_sites = {row["system_id"] for row in data["records"]}
            ledger = []
            for site in index["sites"]:
                sid = site["system_id"]
                admission = admissions[sid]
                discovery = close["discovery"][sid]
                by_site = close["by_site"][sid]
                state = (
                    "QUALIFIED_COMPLETE"
                    if site["first"]
                    else withheld_stage(site, reviewed_sites)
                    if site.get("withheld")
                    else admission["status"]
                    if admission["status"] != "READY_FOR_DISCOVERY"
                    else "TECHNICAL_CONTINUATION"
                    if by_site["technical"]
                    else "CANDIDATE_BUDGET"
                    if discovery.get("candidate_budget_omitted") or discovery.get("budget_omitted")
                    else discovery["status"]
                    if not by_site["measurements"]
                    else "NO_QUALIFIED_MEASURED_COPY"
                )
                ledger.append(
                    dict(
                        system_id=sid,
                        state=state,
                        reviewed_independently=sid in reviewed_sites,
                        withheld_reasons=sorted({x["reason"] for x in site.get("withheld", [])}),
                        role_confirmed_first=bool(site.get("first") and site.get("holo_ligand_role") == "PASS"),
                        admission=admission["status"],
                        scope_reasons=admission["reasons"],
                        **({"holo_scope_evidence": admission["target_scope_evidence"]}
                           if "target_scope_evidence" in admission else {}),
                        **({"measured_holo_blockers":by_site.get('holo_blockers', []),
                            "limited_evidence":by_site.get('limited_evidence', {})} if routes else {}),
                        discovery=discovery["status"],
                        continuation=site_continuations(discovery, by_site),
                        budget_omitted=discovery.get("budget_omitted", len(discovery.get("candidate_budget_omitted", []))),
                        **({"pinned_candidates": discovery["pinned_candidates"]}
                           if "pinned_candidates" in discovery else {}),
                        **({"route": routes[sid]["branch"]} if routes else {}),
                        **({'holo_ligand_role':site['holo_ligand_role']} if 'holo_ligand_role' in site else {}),
                        technical_relations=len(by_site["technical"]),
                        **annotated_site(by_site),
                        **({"candidate_time_budget": by_site["candidate_time_budget"]}
                           if by_site.get("candidate_time_budget") else {}),
                        program_measurements=len(by_site["measurements"]),
                        qualified_pairs=site["qualified_pairs"],
                        qualified_copies=site["qualified_copies"],
                    )
                )
            durable_json(view / "site_outcomes.json", ledger)
            durable_json(view / "qualified_index.json", index)
            durable_json(view / "continuation_plan.json", continuation_plan(
                ledger, sha(run / "dispatch_closeout.json"), sha(view / "site_outcomes.json"),
            ))
            if final.exists():
                require(
                    sha(final / "qualified_index.json")
                    == sha(view / "qualified_index.json")
                    and sha(final / "use_decisions.json") == binding["sha256"],
                    "conflicting prior view",
                )
            else:
                view.rename(final)
        old_names = set(last.get("supersedes", []))
        old_names.add(run.name)
        if last:
            old_names.add(Path(last["current_consumption_root"]).name)
        durable_json(
            pointer,
            dict(
                current_consumption_root=str(final),
                policy=binding,
                review_sha256=expected_sha,
                supersedes=sorted(old_names),
            ),
        )
        target, policy = current_consumer(run)
        require(
            current_index(target, policy, require_independent=True) == index,
            "live index mismatch",
        )
        return summary(index)


def publish_ordinary_availability(run, feedback):
    """Advertise an independently released ordinary lane of an unfinished mixed window."""
    ordinary = run / "ordinary"
    release(ordinary, feedback, sha(feedback))
    bound = {name: sha(run / name) for name in ("dispatch_registration.json", "mixed_routes.json",
                                               "ordinary/current_consumption.json")}
    durable_json(run / "ordinary_available.json", {"files": bound})


def consume_available(run, selection=None, *, direct_unbound=False, review_sha256=None):
    """Prefer the current complete release, otherwise open only the qualified ordinary lane."""
    final = run / "current_consumption.json"
    availability = run / "ordinary_available.json"

    def consume(root):
        review = None
        if review_sha256 is not None:
            from apo_supplemental_review import AdditionalReview
            if root != run:
                raise ValueError("supplemental review requires a sealed window")
            review = AdditionalReview(root, review_sha256)
        view, policy = current_consumer(root)
        require(bool(policy.independent_version), "no independent release is registered")
        if selection is not None:
            return controlled_locator(root, selection, policy, require_independent=True,
                                      direct_unbound=direct_unbound, review=review)
        return current_index(view, policy, require_independent=True,
                             direct_unbound=direct_unbound, review=review)

    if os.path.lexists(final):
        return {"state": "SEALED", "result": consume(run)}
    if (any(run.glob("current_consumption_v*"))
            or os.path.lexists(run / ".current-consumption-required")):
        # Never fall back to a previously approved branch after final publication.
        return {"state": "SEALED", "result": consume(run)}
    if not os.path.lexists(availability):
        return {"state": "PENDING", "result": None}
    snapshot = availability.read_bytes()
    bound = json.loads(snapshot)["files"]
    require(set(bound) == {"dispatch_registration.json", "mixed_routes.json",
                           "ordinary/current_consumption.json"}
            and all(sha(run / name) == checksum for name, checksum in bound.items()),
            "ordinary availability no longer matches the current policy or window")
    result = consume(run / "ordinary")
    if (os.path.lexists(final) or any(run.glob("current_consumption_v*"))
            or os.path.lexists(run / ".current-consumption-required")):
        return {"state": "SEALED", "result": consume(run)}
    require(availability.read_bytes() == snapshot
            and sha(run / "ordinary/current_consumption.json") == bound["ordinary/current_consumption.json"],
            "ordinary availability changed during read")
    return {"state": "ORDINARY_AVAILABLE", "result": result}


def summary(index):
    sites = index["sites"]
    return dict(
        sites=len(sites),
        firsts=sum(bool(v["first"]) for v in sites),
        pairs=sum(v["qualified_pairs"] for v in sites),
        copies=sum(v["qualified_copies"] for v in sites),
    )


def withheld_stage(site, reviewed_sites):
    """Classify a zero after the base policy and the independent review have both run."""
    if site["system_id"] in reviewed_sites:
        return "INDEPENDENT_HOLD"
    if all(row["status"] == "EXCLUDED" for row in site["withheld"]):
        return "BASE_POLICY_EXCLUDED"
    return "BASE_POLICY_HOLD"


def site_continuations(discovery, by_site):
    """Retain technical and budget gaps even when a site already has a first Apo."""
    by_reason = {
        "query_retry_pending": {"QUERY_DEADLINE", "TECHNICAL_QUERY_FAILURE",
                                "QUERY_RETRY_PENDING", "SUPPLEMENTAL_QUERY_INCOMPLETE",
                                "PINNED_HOLO_SOURCE_UNAVAILABLE", "TECHNICAL_HOLO_ADMISSION"},
        "query_retry_exhausted": {"QUERY_RETRY_BUDGET_EXHAUSTED"},
    }
    pending = [label for label, states in by_reason.items()
               if discovery["status"] in states
               or discovery.get("supplement", {}).get("status") in states]
    if (discovery.get("sequence_query_errors") or discovery.get("accession_query_errors")
            or discovery.get("supplement", {}).get("accession_query_errors")) and "query_retry_pending" not in pending:
        pending.append("query_retry_pending")
    if discovery.get("revision_gaps") or discovery.get("supplement", {}).get("revision_gaps"):
        pending.append("revision_metadata")
    slow = set(by_site.get("candidate_time_budget", ()))
    if slow:
        pending.append("candidate_time_budget")
    remaining = set()
    for pdb in by_site["technical"].keys() - slow:
        remaining.update(by_site.get("technical_classes", {}).get(pdb) or ["source_or_readback"])
    if any(x["all_unlocatable"] for x in by_site.get("projection_holds", {}).values()):
        remaining.add("projection_unlocatable")
    pending.extend(sorted(remaining))
    if by_site.get("assignment_budget_candidates"):
        pending.append("assignment_budget")
    if (discovery.get("candidate_budget_omitted") or discovery.get("budget_omitted")
            or discovery.get("supplement", {}).get("budget_omitted")):
        pending.append("candidate_budget")
    return pending


def continuation_plan(ledger, dispatch_sha256, ledger_sha256):
    """Produce independent, bounded follow-up lanes while preserving released firsts."""
    priority = {
        **ACTIONS,
        "query_retry_pending": "retry_query",
        "query_retry_exhausted": "retry_query_in_new_budget",
        "revision_metadata": "recover_revision_metadata",
        "candidate_budget": "continue_candidate_budget",
        "assignment_budget": "continue_chain_assignments",
        "candidate_time_budget": "retry_timed_out_candidates",
    }
    idle = {"ZERO_JOINT_CANDIDATES", "ZERO_CANDIDATES", "OBSERVED_EMPTY"}
    tasks = []
    for site in ledger:
        actions = [priority[k] for k in site["continuation"] if k in priority]
        state = site["state"]
        blocked_identity = site["discovery"] in ("REQUIRED_CHAIN_MAPPING_UNRESOLVED", "CHAIN_MAPPING_UNRESOLVED")
        if not actions and state == "QUALIFIED_COMPLETE":
            continue
        if state == "BASE_POLICY_EXCLUDED" and not actions:
            continue
        if blocked_identity:
            actions.append("review_chain_identity")
        elif state != "QUALIFIED_COMPLETE" and state not in idle and not actions:
            actions.append("review_scientific_evidence")
        elif state in idle and not actions:
            actions.append("recheck_on_new_archive")
        if actions:
            tasks.append({
                "system_id": site["system_id"], "actions": actions,
                **({"followup_candidates": site["followup_candidates"]} if site.get("followup_candidates") else {}),
                "preserve_released_first": state == "QUALIFIED_COMPLETE",
                "discovery": site["discovery"], "state": state,
                **({"timed_out_candidates": site["candidate_time_budget"]}
                   if site.get("candidate_time_budget") else {}),
            })
    return {"dispatch_sha256": dispatch_sha256, "site_outcomes_sha256": ledger_sha256, "tasks": tasks}


def consume_conformation(view, selection):
    """Reopen one measured conformation, outside the complete empty-site index."""
    sid, pdb = selection["system_id"], selection["candidate"]
    require(re.fullmatch(r"holo:[A-Za-z0-9]{4}:[A-Za-z0-9]+", sid)
            and re.fullmatch(r"[A-Z0-9]{4}", pdb), "invalid conformation locator")
    root = view.parent
    samples, _ = sealed(root)
    case = samples.get(sid)
    require(case is not None, "conformation Holo is outside the frozen roster")
    site = read_json(root / "dispatch_closeout.json")["by_site"][sid]
    evidence = site.get("limited_evidence", {}).get(pdb, {})
    require("observed_conformation_evidence" in evidence.get("evidence_fields", ())
            and evidence["screen_sha256"] == selection["screen_sha256"], "no matching sealed conformation")
    branch = root / "ordinary"
    screen_path = branch / "by_site" / sid.replace(":", "_") / "screen" / pdb / "screen.json"
    require(sha(screen_path) == selection["screen_sha256"], "conformation evidence changed")
    screen = read_json(screen_path)
    require((screen["system_id"], screen["pdb"]) == (sid, pdb), "conformation source identity changed")
    keys = ("assembly", "model", "instance")
    rows = [row for row in screen["observed_conformation_evidence"]
            if all(row[k] == selection[k] for k in keys)]
    require(len(rows) == 1 and rows[0].get("standard_delivery_licensed") is False,
            "conformation locator does not define one limited observation")
    row, = rows
    pin = read_json(branch / "resolved_sources.json")[pdb]
    candidate_path, digest, _, revision = pin["source"]
    require(digest == screen["input"]["source_sha256"] == sha(Path(candidate_path))
            and revision == screen["input"]["revision"]
            and sha(Path(case["source_uri"])) == case["identity"]["source_sha256"],
            "conformation original or revision changed")
    return dict(system_id=sid, candidate=pdb, scope="limited_conformation_observation",
                empty_site_use_licensed=False, evidence=row, screen_sha256=selection["screen_sha256"],
                holo_original={"path": case["source_uri"], "sha256": case["identity"]["source_sha256"]},
                candidate_original={"path": candidate_path, "sha256": digest, "revision": revision})


def main():
    p = argparse.ArgumentParser(description=__doc__)
    commands = p.add_subparsers(dest="mode", required=True)
    c = commands.add_parser("check")
    c.add_argument("freeze", type=Path)
    c.add_argument("batch")
    c.add_argument("policy", type=Path)
    f = commands.add_parser("freeze")
    f.add_argument("jsonl", type=Path)
    f.add_argument("catalog", type=Path)
    f.add_argument("directory", type=Path)
    q = commands.add_parser("review")
    q.add_argument("run", type=Path)
    q.add_argument("scorer", type=Path)
    q.add_argument("scorer_sha256")
    q.add_argument("output", type=Path)
    r = commands.add_parser("release")
    r.add_argument("run", type=Path)
    r.add_argument("review", type=Path)
    r.add_argument("review_sha256")
    r.add_argument("--previous-pointer")
    av = commands.add_parser("consume-available")
    av.add_argument("run", type=Path)
    av.add_argument("--locator", type=Path)
    av.add_argument("--direct-unbound", action="store_true")
    av.add_argument("--review-sha256", help="pin accepted.json and enforce supplemental review restrictions")
    x = commands.add_parser("consume")
    x.add_argument("run", type=Path)
    x.add_argument("--direct-unbound", action="store_true")
    x.add_argument("--review-sha256", help="pin accepted.json and enforce supplemental review restrictions")
    locators = x.add_mutually_exclusive_group()
    locators.add_argument("--locator", type=Path)
    locators.add_argument("--conformation-locator", type=Path)
    a = p.parse_args()
    if a.mode == "check":
        require(
            re.fullmatch(r"smoke|natural_(?:0[1-9]|10)|part_[0-9]{6}", a.batch),
            "invalid batch",
        )
        manifest = read_json(a.freeze)
        file = a.freeze.parent / (a.batch + ".json")
        data = read_json(file)
        require(
            sha(file) == manifest["files"][file.name]
            and 1 <= len(data) <= 100
            and len({r["id"] for r in data}) == len(data),
            "invalid frozen roster",
        )
        stat = Path(manifest["catalog"]).stat()
        require(
            (stat.st_size, stat.st_mtime_ns)
            == (manifest["catalog_size_bytes"], manifest["catalog_mtime_ns"]),
            "catalog changed",
        )
        from apo_c_use_decisions import UseDecisions

        doc = read_json(a.policy)
        UseDecisions(doc, binding={"version": doc["version"], "sha256": sha(a.policy)})
        print(
            json.dumps(
                dict(
                    batch=a.batch,
                    sites=len(data),
                    roster_sha256=sha(file),
                    policy_sha256=sha(a.policy),
                )
            )
        )
        return
    if a.mode == "freeze":
        freeze(a.jsonl, a.catalog, a.directory)
        return
    run = a.run.resolve(strict=True)
    if a.mode == "review":
        result = review(run, a.scorer, a.scorer_sha256, a.output)
    elif a.mode == "release":
        result = release(run, a.review, a.review_sha256, a.previous_pointer)
    elif a.mode == "consume-available":
        result = consume_available(run, read_json(a.locator) if a.locator else None,
                                   direct_unbound=a.direct_unbound, review_sha256=a.review_sha256)
    elif a.review_sha256 is not None:
        require(not a.conformation_locator, "conformation locator does not establish supplemental clearance")
        result = consume_available(run, read_json(a.locator) if a.locator else None,
                                   direct_unbound=a.direct_unbound, review_sha256=a.review_sha256)
        require(result["state"] == "SEALED", "reviewed window unavailable")
        result = result["result"]
    else:
        view, policy = current_consumer(run)
        require(
            bool(policy.independent_version), "no independent release is registered"
        )
        if a.conformation_locator:
            require(not a.direct_unbound, "a conformation locator cannot establish direct unbound evidence")
            result = consume_conformation(view, read_json(a.conformation_locator))
        else:
            result = (
                controlled_locator(run, read_json(a.locator), policy, require_independent=True,
                                   direct_unbound=a.direct_unbound)
                if a.locator
                else current_index(view, policy, require_independent=True, direct_unbound=a.direct_unbound)
            )
    print(json.dumps(result, sort_keys=True))


if __name__ == "__main__":
    main()
