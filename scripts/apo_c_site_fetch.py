"""Resolve pinned originals once per run and screen each target as its file becomes available."""
from collections import defaultdict, deque
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, ThreadPoolExecutor, wait
from datetime import datetime
from multiprocessing import get_context
from pathlib import Path
import os
import re
import sys
import shutil
import time

from apo_c_autopilot import DownloadBudgetExceeded, fetch_candidate
from apo_c_site_sources import check_original, from_history, history_index, sealed_source_receipts
from apo_c_site_run import outside_xray_scope, writer_lock
from apo_c_pilot import next_attempt, now, read_json, sha, write_json
from holo_archive_runtime import Archive, durable_json, sync_path


class SourceValidationError(ValueError):
    """An individual fixed-coordinate source cannot be verified."""


def shared_fetch_store(root, fetch_workers, limit, deadline):
    """Bind one set of download lanes and attempt limits to a shared cache."""
    proof = root / "pool.json"
    options = dict(format="mmcif_gz", fetch_workers=fetch_workers, max_attempts=limit, deadline=deadline)
    with writer_lock(root / ".pool.lock"):
        if proof.is_file():
            if read_json(proof) != options:
                raise ValueError("shared archive pool policy differs")
        else:
            durable_json(proof, options)
    return root / "pinned_fetch"


def slot_wait_only(trace):
    """Exclude proven local waits, while charging interrupted/unknown transactions."""
    return trace.get("phase") == "QUEUE" and trace.get("http_started") is False


def fetch_one(root, pin, archive, limit, deadline, receipts=(), *, cache_only=False, pause=None,
              defer_retry=False, shared_store=None):
    pdb, rev = pin['pdb'], pin['revision']
    if not re.fullmatch('[A-Z0-9]{4}', pdb) or not re.fullmatch(r'\d+\.\d+', rev):
        raise ValueError('invalid frozen archive identity')
    store = root / 'pinned_fetch' / (pdb + '-v' + rev)
    store.mkdir(parents=True, exist_ok=True)
    if shared_store is None or cache_only or pin.get('source'):
        with writer_lock(store / '.fetch.lock') as lease_fd:
            local = fetch_locked(pin, store, archive, limit, deadline, receipts, cache_only, pause,
                                 lease_fd, defer_retry)
        if local is not None or shared_store is None:
            return local
    store = shared_store / store.name
    with writer_lock(store / '.fetch.lock') as lease_fd:
        source = fetch_locked(pin, store, archive, limit, deadline, (), cache_only, pause, lease_fd,
                              defer_retry, owner=str(root))
        if source and source.get('source'):
            return dict(pin, source=source['source'], origin='shared_archive_download', receipt=source['receipt'])
        return source


def fetch_locked(pin, store, archive, limit, deadline, receipts, cache_only, pause, lease_fd, defer_retry,
                 *, owner=None):
    pdb, rev = pin['pdb'], pin['revision']
    proof = store / 'source.json'

    def check(source):
        try:
            check_original(pin, source['source'])
            if (source.get('origin') == 'historical_apo_fetch'
                    and sha(Path(source['receipt'])) != source['receipt_sha256']):
                raise ValueError(f'historical receipt changed for {pdb}')
        except (OSError, ValueError, RuntimeError, KeyError, TypeError) as error:
            raise SourceValidationError(str(error)) from error
        return source

    if pin.get('source'):
        return check(pin)
    if proof.exists():
        try:
            source = read_json(proof)
        except (OSError, ValueError) as error:
            raise SourceValidationError(str(error)) from error
        return check(source)

    key = f'{pdb}.v{rev.replace(".", "-")}.json'
    # The FETCHED receipt can survive a stop before the source manifest is published.
    def adopt(receipt):
        row = read_json(receipt)
        if row.get('status') != 'FETCHED' or row.get('revision') != rev:
            raise SourceValidationError(f'incorrect fetch receipt for {pdb} v{rev}')
        source = dict(pin, source=[row['path'],row['sha256'],row['bytes'],rev],
                      origin='archive_download',receipt=str(receipt))
        if pin.get('expected_sha256') and pin['expected_sha256'] != row['sha256']:
            raise SourceValidationError(f'pinned checksum differs for {pdb} v{rev}')
        check(source)
        write_json(proof, source)
        (receipt.parents[1] / 'downloaded.cif.gz').unlink(missing_ok=True)
        return source

    permanent = None
    for history in sorted(store.glob('attempt-*/fetch/' + key)):
        old = read_json(history)
        if old['status'] == 'FETCHED':
            return adopt(history)
        if old.get('permanent') or old.get('request', {}).get('http_status') in (404, 410) or old.get('request', {}).get('exit_code') == 63:
            permanent = history
    for attempt in sorted(store.glob('attempt-*')):
        raw, transfer = attempt / 'downloaded.cif.gz', attempt / 'transfer.json'
        receipt = attempt / 'fetch' / key
        if receipt.exists() or not (raw.is_file() and transfer.is_file()):
            continue
        trace = read_json(transfer)
        if not trace.get('complete_sha256'):
            continue
        original = [str(raw), trace['complete_sha256'], trace['bytes_received'], rev]
        try:
            check_original(pin, original)
        except (ValueError, RuntimeError, OSError) as error:
            durable_json(attempt / 'recovery_error.json', dict(reason=str(error)))
            continue
        path = attempt / 'raw' / f'{pdb.lower()}-v{rev}.cif.gz'
        path.parent.mkdir(exist_ok=True)
        # Recover a complete download even if the process stopped before fetch_candidate wrote its receipt.
        if not path.exists():
            shutil.copyfile(raw, path.with_suffix('.pending'))
            sync_path(path.with_suffix('.pending'))
            path.with_suffix('.pending').replace(path)
            sync_path(path.parent)
        write_json(receipt, dict(status='FETCHED', path=str(path), sha256=original[1],
                                 bytes=original[2], revision=rev, request=trace))
        return adopt(receipt)
    cached, rejected = from_history(pin, receipts)
    if rejected:
        durable_json(store / 'rejected_cache.json', rejected)
    if cached:
        write_json(proof, cached)
        return cached
    if permanent:
        return dict(pin, source=None, origin='fetch_incomplete', receipt=str(permanent))
    if cache_only:
        # A rejected or stale cache entry may still be recoverable from the pinned archive.
        return None
    attempts = sorted(store.glob('attempt-*/started.json'))
    local_waits = sum(slot_wait_only(read_json(p.with_name('transfer.json'))) for p in attempts
                      if p.with_name('transfer.json').is_file())
    used = len(attempts) - local_waits
    max_local_waits = 4
    if local_waits >= max_local_waits and used < limit:
        return dict(pin, source=None, origin='archive_slot_queue_exhausted', receipt=str(store))
    number = int(attempts[-1].parent.name.rsplit('-', 1)[1]) if attempts else 0
    due_file = store / f'attempt-{number:03d}' / 'retry_after.json'
    if defer_retry and used < limit and due_file.is_file():
        due = read_json(due_file)['due_epoch']
        if due > time.time():
            return {'retry_due_epoch': due}
    while used < limit and local_waits < max_local_waits:
        if pause is not None and pause():
            return None
        number += 1
        attempt = store / f'attempt-{number:03d}'
        attempt.mkdir(exist_ok=True)
        started = dict(pdb=pdb, revision=rev, started_utc=now())
        if owner is not None:
            started['owner'] = owner
        durable_json(attempt / 'started.json', started)
        trace = {}

        def transport(url, max_bytes, seconds):
            trace.update(url=url, started_utc=now())
            body = attempt / 'downloaded.cif.gz'
            try:
                headers = archive.request(url, 'get', body, seconds, trace,
                                          queue_deadline=time.monotonic()+min(seconds, 15), max_bytes=max_bytes,
                                          lease_fds=(lease_fd,))
                size = body.stat().st_size
                declared = headers.get('content-length')
                if (trace.get('http_status') != 200 or not size or size > max_bytes or
                        (declared is not None and int(declared) != size)):
                    raise DownloadBudgetExceeded('incomplete original or unexpected HTTP response', trace)
                trace['declared_bytes'] = int(declared) if declared is not None else None
                sync_path(body)
                trace['complete_sha256'] = sha(body)
                return body.read_bytes(), trace
            except OSError as error:
                raise DownloadBudgetExceeded(str(error), trace) from error
            finally:
                trace['bytes_received'] = trace.get('body_bytes', body.stat().st_size if body.exists() else 0)
                trace['finished_utc'] = now()
                durable_json(attempt / 'transfer.json', trace)
                if not trace.get('complete_sha256'):
                    body.unlink(missing_ok=True)

        cfg = dict(download_transport=transport, max_compressed_bytes=20_000_000,
                   download_deadline_seconds=deadline, max_candidate_download_attempts=1)
        fetched = fetch_candidate(attempt, pdb, {}, cfg, rev)
        receipt = attempt / 'fetch' / key
        if fetched:
            return adopt(receipt)
        waited = slot_wait_only(trace)
        local_waits += waited
        used += not waited
        if read_json(receipt).get('permanent') or trace.get('http_status') in (404,410) or trace.get('exit_code') == 63:
            break
        if used < limit and local_waits < max_local_waits:
            delay = min(local_waits if waited else used, 3)
            if defer_retry:
                # Keep the wake time on disk; reclaiming this revision cannot reset its budget.
                due = datetime.fromisoformat(trace.get('finished_utc') or now()).timestamp() + delay
                durable_json(attempt / 'retry_after.json', {'due_epoch': due})
                return {'retry_due_epoch': due}
            time.sleep(delay)
    origin = 'archive_slot_queue_exhausted' if used < limit and local_waits >= max_local_waits else 'fetch_incomplete'
    return dict(pin, source=None, origin=origin, receipt=str(store))


def validate_online_bundle():
    """Fail before writing a run when the online screening bundle is incomplete."""
    try:
        from apo_c_coordinate_screen import screen
        from verify_apo_c_coordinate_screen import _native_receipt as deliver_pair
    except (ImportError, AttributeError) as error:
        raise RuntimeError(
            "online Apo screening bundle is incomplete: "
            "apo_c_coordinate_screen.screen and "
            "verify_apo_c_coordinate_screen.deliver_pair are required"
        ) from error
    if not callable(screen) or not callable(deliver_pair):
        raise RuntimeError("online Apo screening bundle exports are not callable")
    return screen, deliver_pair


class DeliveryGeometryRejected(ValueError):
    """The independent readback rejected a structurally proposed pair."""


def unresolved_residue_scope(error):
    import re
    import traceback

    if not re.fullmatch(r"multiple residues at label_seq [0-9]+", str(error)):
        return False
    frames = {(Path(frame.filename).name, frame.name)
              for frame in traceback.extract_tb(error.__traceback__)}
    return {("apo_c_triplet_regression.py", "residue_index"),
            ("apo_c_complete_site.py", "single_receptor_conformer_clearance")} <= frames


def unresolved_crystal_frame(error):
    import traceback

    if str(error) != "Grids work only with the standard orientation of crystal frame (SCALEn)":
        return False
    frames = {(Path(frame.filename).name, frame.name)
              for frame in traceback.extract_tb(error.__traceback__)}
    if ("verify_apo_c_coordinate_screen.py", "real_site") not in frames:
        return False
    guard_calls = {function for filename, function in frames if filename == "apo_c_site_guard.py"}
    return ("crystal_steric_clearance" in guard_calls or
            ("build_neighbor_index" in guard_calls and
             bool({"candidate_neighborhood", "holo_neighborhood"} & guard_calls)))


def missing_candidate_original(decision_path, error):
    from apo_c_screen_evidence import read_screen_evidence

    observed = read_json(decision_path)
    original = observed.get("candidate_source")
    if original is None:
        original = read_screen_evidence(decision_path.parent, observed).get("candidate_source")
    if not original or not original.get("path") or not original.get("sha256"):
        return None
    path = original["path"]
    # The failure must name that exact pinned path. A missing artifact, a
    # malformed receipt or a permissions failure needs its own diagnosis.
    if getattr(error, "filename", None) != path and path not in str(error):
        return None
    if Path(path).exists():
        return None
    return dict(status="RETRYABLE_TECHNICAL", reason="APO_REFERENCE_MISSING",
                path=path, expected_sha256=original["sha256"])


def publish_pair(root, sid, pdb, deliver_pair):
    from apo_c_use_decisions import UsePolicyError, resolve_publication
    from apo_c_holo_reference import HoloReferenceFileError
    from apo_c_site_run import CompleteCandidateTimeout

    folder = root / 'by_site' / sid.replace(':', '_')
    rejected = folder / 'deliveries' / (pdb + '.rejected.json')
    technical = folder / 'deliveries' / (pdb + '.technical.json')
    fingerprint = sha(folder / 'screen' / pdb / 'screen.json')
    if rejected.is_file() and read_json(rejected).get('screen_sha256') == fingerprint:
        return None
    technical.parent.mkdir(parents=True, exist_ok=True)
    try:
        resolve_publication(root)
        try:
            receipt = deliver_pair(root, sid, pdb)
        except RuntimeError as error:
            if not unresolved_crystal_frame(error):
                raise
            raise DeliveryGeometryRejected(
                "PHYSICAL_READBACK_SCOPE_UNRESOLVED: unsupported crystal frame orientation (SCALEn)"
            ) from error
        # A worker can complete after the controlling evidence changes. Raw
        # receipts contain observations; publication must use current eligibility.
        _, policy = resolve_publication(root)
        if receipt and ((receipt["system_id"], receipt["pdb"]) != (sid, pdb)
                        or receipt["screen_sha256"] != fingerprint):
            raise ValueError("late receipt does not match the submitted observation")
        view = policy.receipt(receipt) if receipt is not None else None
    except (HoloReferenceFileError, UsePolicyError, CompleteCandidateTimeout) as error:
        previous = read_json(technical) if technical.is_file() else {}
        if isinstance(error, UsePolicyError):
            details = error.as_receipt()
        else:
            details = {'status': 'RETRYABLE_TECHNICAL', 'reason': error.reason}
            if isinstance(error, HoloReferenceFileError):
                details.update(path=error.path, expected_sha256=error.expected_sha256)
        durable_json(technical, dict(details, system_id=sid, pdb=pdb, screen_sha256=fingerprint,
                                    updated_utc=now(), attempts=previous.get('attempts', 0) + 1))
        return None
    except (FileNotFoundError, RuntimeError) as error:
        details = missing_candidate_original(folder / "screen" / pdb / "screen.json", error)
        if details is None:
            raise
        previous = read_json(technical) if technical.is_file() else {}
        durable_json(technical, dict(details, system_id=sid, pdb=pdb, screen_sha256=fingerprint,
                                     updated_utc=now(), attempts=previous.get("attempts", 0) + 1))
        return None
    except (DeliveryGeometryRejected, ValueError) as error:
        if isinstance(error, DeliveryGeometryRejected):
            reason = str(error)
        elif unresolved_residue_scope(error):
            reason = "PHYSICAL_READBACK_SCOPE_UNRESOLVED: " + str(error)
        else:
            raise
        durable_json(rejected, dict(system_id=sid, pdb=pdb, screen_sha256=fingerprint,
                                    reason=reason, rejected_utc=now()))
        technical.unlink(missing_ok=True)
        return None
    technical.unlink(missing_ok=True)
    return view if view and view['records'] else None


def exit_with_controller(controller_pid):
    # Linux spawn workers can otherwise remain alive holding pool pipes after a
    # SIGKILL on the controller. Check ppid after prctl to cover the spawn race.
    if sys.platform.startswith('linux'):
        import ctypes
        import signal
        libc = ctypes.CDLL(None, use_errno=True)
        if libc.prctl(1, signal.SIGKILL, 0, 0, 0) != 0:  # PR_SET_PDEATHSIG
            raise OSError(ctypes.get_errno(), 'could not bind worker lifetime to its controller')
        if os.getppid() != controller_pid:
            os._exit(1)


def start_worker(controller_pid, metadata_root):
    exit_with_controller(controller_pid)
    if metadata_root is not None:
        from contextlib import ExitStack
        import atexit
        from apo_c_complete_online import log_metadata_traffic

        scope = ExitStack()
        scope.enter_context(log_metadata_traffic(metadata_root))
        atexit.register(scope.close)


def run_measurement(measure, job):
    from apo_c_worker_budget import cpu_lease

    with cpu_lease():
        return measure(job)


def readback_one(root, sid, pdb, *, complete=False):
    # This worker may outlive an abruptly killed controller. The next process
    # must serialize writes to the same site's shared Holo assembly.
    if complete:
        from apo_c_complete_site import online_complete_receipt as deliver_pair
    else:
        from verify_apo_c_coordinate_screen import _native_receipt as deliver_pair
    from apo_c_worker_budget import cpu_lease

    with writer_lock(root / 'by_site' / sid.replace(':', '_') / 'deliveries' / '.publish.lock'), cpu_lease():
        receipt = publish_pair(root, sid, pdb, deliver_pair)
    return receipt['verified_utc'] if receipt is not None else None


def screen_as_ready(root, jobs, workers, fetch_workers, limit, deadline, cache_runs=None, cache_before=None,
                    *, catalog=None, pause=None, priority=True, started_utc=None, rounds=False, async_delivery=False,
                    release_retry_slot=False, deferred_sites=None, complete=False, network_revision_limit=None,
                    shared_fetch_root=None, require_independent_first=False, log_worker_metadata=False,
                    delivery_workers=1):
    from apo_c_use_decisions import UsePolicyError, resolve_publication, verified_view

    if not 1 <= delivery_workers <= 8 or (delivery_workers != 1 and not async_delivery):
        raise ValueError("invalid bounded readback worker configuration")
    if complete:
        from apo_c_complete_site import complete_screen_job as screen, online_complete_receipt as deliver_pair
    else:
        screen, deliver_pair = validate_online_bundle()
    from apo_c_worker_budget import cpu_lease

    resolve_publication(root)
    clock, start = time.monotonic(), now()
    start_epoch = datetime.fromisoformat(started_utc or start).timestamp()
    stop = pause or (lambda: False)
    relations = defaultdict(list)
    for job in jobs:
        relations[job[2]].append(job)
    deferred_sites = deferred_sites or {}
    distinct_pinned_files = len(relations)
    snapshot_hits = sum(bool(rows[0][4].get('source')) for rows in relations.values())
    deferred_files = []
    sites = {pdb: {job[1] for job in rows} for pdb, rows in relations.items()}
    archive_root = shared_fetch_root or root
    archive = Archive(archive_root / 'fetch_slots', fetch_workers + 1, 1)
    shared_store = (shared_fetch_store(shared_fetch_root, fetch_workers, limit, deadline)
                    if shared_fetch_root is not None else None)

    def run_attempts():
        attempts = list(root.glob("pinned_fetch/*/attempt-*/started.json"))
        if shared_store is not None:
            for pdb, rows in relations.items():
                pin = rows[0][4]
                path = shared_store / (pdb + "-v" + pin["revision"])
                attempts.extend(p for p in path.glob("attempt-*/started.json")
                                if read_json(p).get("owner") == str(root))
        return sorted(attempts)

    wanted = {}
    network_started = {p.parent.parent.name.split("-v")[0] for p in run_attempts()}
    cache_pending, ready = deque(), deque()
    local_work = defaultdict(int)
    resolved, first, delivered = {}, {}, {}

    observations = {}
    active_policy = None

    def remember(sid, pdb, stamp):
        path = root / "by_site" / sid.replace(":", "_") / "deliveries" / (pdb + ".verified.json")
        observations[sid, pdb] = path, stamp
        refresh_first(force=True, only=(sid, pdb))

    def refresh_first(force=False, only=None):
        nonlocal active_policy
        current_root, policy = resolve_publication(root)
        selected = current_root, policy.binding
        if not force and selected == active_policy:
            return
        rebuild = selected != active_policy or only is None
        if rebuild:
            items = observations.items()
            delivered.clear()
        else:
            items = [(only, observations[only])]
            delivered.pop(only, None)
        active_policy = selected
        for (sid, pdb), (path, _) in items:
            try:
                receipt = verified_view(root, sid, pdb, require_independent=require_independent_first)
            except UsePolicyError as error:
                if error.reason != "PAIR_READBACK_RETRYABLE":
                    raise
                continue
            except FileNotFoundError:
                # A late execution receipt is not published by an older curation view.
                if current_root == root.resolve() or not path.is_file():
                    raise
                continue
            if receipt["records"]:
                stamp = receipt["verified_utc"]
                delivered[sid,pdb] = dict(system_id=sid, pdb=pdb, pair_verified_utc=stamp,
                    observed_this_invocation_s=round(time.monotonic()-clock, 4),
                    seconds_since_run_start=round(datetime.fromisoformat(stamp).timestamp()-start_epoch, 4))
        if not rebuild and only in delivered:
            event=delivered[only]
            sid,pdb=only
            old=first.get(sid)
            if old is None or (event["pair_verified_utc"],pdb)<(old["pair_verified_utc"],old["pdb"]):
                first[sid]=event
            return
        first.clear()
        for event in sorted(delivered.values(), key=lambda row: (row["pair_verified_utc"], row["pdb"])):
            first.setdefault(event["system_id"],event)

    for f in root.glob('by_site/*/deliveries/*.verified.json'):
        receipt = read_json(f)
        sid, pdb = receipt['system_id'], receipt['pdb']
        if sid in sites.get(pdb, ()):
            screen_path = root / 'by_site' / sid.replace(':', '_') / 'screen' / pdb / 'screen.json'
            if screen_path.is_file() and sha(screen_path) == receipt['screen_sha256']:
                observations[sid,pdb] = f,receipt["verified_utc"]
    refresh_first(force=True)

    for pdb, rows in list(relations.items()):
        pin, row = rows[0][4:6]
        metadata = row['rcsb_accession_info']
        if row.get('rcsb_id', pdb) != pdb or pin['pdb'] != pdb or pin['revision'] != f"{metadata['major_revision']}.{metadata['minor_revision']}":
            raise ValueError(f'metadata revision disagrees with frozen source: {pdb}')
        if outside_xray_scope(row) and not (complete and row.get("complete_method_scope")=="REVIEWED_ELECTRON_MICROSCOPY"):
            resolved[pdb] = dict(pin, source=None, origin='method_outside_scope', receipt=None)
            ready.extend(((*job[:4], resolved[pdb], *job[5:]), 'scope') for job in rows)
        else:
            active_rows = []
            for job in rows:
                if job[1] in deferred_sites:
                    source = dict(pin, source=None, origin='holo_scope_deferred', receipt=None,
                                  holo_scope_blockers=deferred_sites[job[1]])
                    ready.append(((*job[:4], source, *job[5:]), 'scope'))
                else:
                    active_rows.append(job)
            if not active_rows:
                deferred_files.append(pdb)
                resolved[pdb] = dict(pin, source=None, origin='holo_scope_deferred', receipt=None)
                del relations[pdb]
                del sites[pdb]
                continue
            relations[pdb] = active_rows
            sites[pdb] = {job[1] for job in active_rows}
            cache_pending.append(pdb)
            for sid in sites[pdb]:
                local_work[sid] += 1
            if not pin.get('source'):
                wanted[pdb] = pin['revision']

    allowed_holo = None
    if catalog:
        allowed_holo = set()
        frozen_view = cache_runs / 'eligible_runs.json' if cache_runs else None
        if frozen_view and frozen_view.is_file():
            allowed_holo = set(read_json(frozen_view))
    historical = history_index(cache_runs or root.parent, wanted, root, cache_before, allowed_holo=allowed_holo)
    sealed = sealed_source_receipts(catalog, wanted, cache_before) if catalog else {}
    worker_options = dict(mp_context=get_context('spawn'), initializer=start_worker,
                          initargs=(os.getpid(), root if log_worker_metadata else None))
    with (ProcessPoolExecutor(workers, **worker_options) as measurements,
          ThreadPoolExecutor(fetch_workers) as networking,
          ThreadPoolExecutor(min(4, workers)) as cached_files,
          ProcessPoolExecutor(delivery_workers, **worker_options) as exports):
        pending = {}
        cold = {}
        active = defaultdict(int)
        order = {pdb: i for i, pdb in enumerate(relations)}
        running = defaultdict(int)

        def submit(pool, method, kind, pdb, *args, source_kind=None, **kwargs):
            pending[pool.submit(method, *args, **kwargs)] = (kind, pdb, source_kind)
            running[kind] += 1

        def next_cold():
            refresh_first()
            if not priority:
                if cache_pending or running['cache'] or any(local_work.values()):
                    return None
                return min((p for p in cold if deadlines.get(p,0) <= time.time()), key=order.__getitem__, default=None)
            # Dict preserves the original cross-site wave order. Lower the priority
            # only once every consuming site has a verified first delivery.
            fallback, supplemental = None, None
            waiting_local = False
            candidates = (p for p in cold if deadlines.get(p,0) <= time.time())
            def wave(pdb):
                eligible = [s for s in sites[pdb] if s not in first and not local_work[s]]
                return min((depths[s] for s in eligible), default=float('inf')), order[pdb]
            for pdb in sorted(candidates, key=wave if rounds else order.__getitem__):
                uncovered = sites[pdb] - first.keys()
                eligible = {sid for sid in uncovered if not local_work[sid]}
                if any(not active[sid] for sid in eligible):
                    return pdb
                if eligible and fallback is None:
                    fallback = pdb
                if uncovered and not eligible:
                    waiting_local = True
                elif not uncovered and supplemental is None:
                    supplemental = pdb
            if fallback:
                return fallback
            if not waiting_local and not cache_pending and not running['cache']:
                return supplemental
            return None

        readbacks = []
        delivering_sites = set()
        metrics = dict(delivery_workers=delivery_workers if async_delivery else 0, dispatches=[], extra_wait_max_s=0., export_queue_peak=0, export_wait_max_s=0.,
                       released_retries=0, queue_samples=[])
        next_sample = 0.0
        depths = defaultdict(int)
        counted = network_started.copy()
        for pdb in counted:
            for sid in sites.get(pdb, ()):
                depths[sid] += 1
        queued_at = {}
        deadlines = {}
        export_bound = max(2, workers * 2)

        def finish_site(sid, origin):
            if origin == 'cache':
                local_work[sid] -= 1
            elif origin == 'network':
                active[sid] -= 1

        while pending or cache_pending or ready or cold or readbacks:
            current = time.monotonic()
            if current >= next_sample:
                metrics["queue_samples"].append(dict(seconds=round(current-clock, 3),
                    ready=len(ready), pending_local=len(cache_pending), pending_cold=len(cold),
                    pending_readbacks=len(readbacks), active=dict(running)))
                next_sample = current + 5
            # Drain accepted work even on pause, while keeping one writer per site.
            while running['delivery'] < delivery_workers:
                eligible = (i for i, item in enumerate(readbacks) if item[0] not in delivering_sites)
                index = min(eligible, key=lambda i: (readbacks[i][0] in first, i), default=None)
                if index is None:
                    break
                sid, pdb, origin, since = readbacks.pop(index)
                delivering_sites.add(sid)
                metrics['export_wait_max_s'] = max(metrics['export_wait_max_s'], time.monotonic()-since)
                submit(exports, readback_one, 'delivery', pdb, root, sid, pdb, source_kind=(sid,origin),
                       **({"complete": True} if complete else {}))
            if not stop():
                while ready and running['screen'] < workers and (not async_delivery or
                        len(readbacks) + running['screen'] + running['delivery'] < export_bound):
                    job, source_kind = ready.popleft()
                    submit(measurements, run_measurement, 'screen', job[2], screen, job, source_kind=source_kind)
                while cache_pending and running['cache'] < min(4, workers):
                    pdb = cache_pending.popleft()
                    refs = tuple(sealed.get(pdb, ())) + tuple(historical.get(pdb, ()))
                    submit(cached_files, fetch_one, 'cache', pdb, root, relations[pdb][0][4],
                           archive, limit, deadline, refs, cache_only=True, shared_store=shared_store)
                while cold and running['network'] < fetch_workers:
                    pdb = next_cold()
                    if pdb is None:
                        break
                    cold.pop(pdb)
                    deadlines.pop(pdb, None)
                    if (network_revision_limit is not None and pdb not in network_started
                            and len(network_started) >= network_revision_limit):
                        result = dict(relations[pdb][0][4], source=None, origin="network_revision_budget_exhausted")
                        resolved[pdb] = result
                        ready.extend(((*job[:4],result,*job[5:]),"budget") for job in relations[pdb])
                        continue
                    network_started.add(pdb)
                    age = time.monotonic() - queued_at[pdb]
                    extra = sites[pdb] <= first.keys()
                    if extra:
                        metrics['extra_wait_max_s'] = max(metrics['extra_wait_max_s'], age)
                    if pdb not in counted:
                        counted.add(pdb)
                        for sid in sites[pdb]:
                            depths[sid] += 1
                    metrics['dispatches'].append(dict(pdb=pdb, since_start_s=round(time.time()-start_epoch,4),
                        extra=extra, ready_wait_s=round(age,4), depths={s:depths[s] for s in sorted(sites[pdb])},
                        covered=len(first)))
                    for sid in sites[pdb]:
                        active[sid] += 1
                    submit(networking, fetch_one, 'network', pdb, root, relations[pdb][0][4],
                           archive, limit, deadline, pause=stop, defer_retry=release_retry_slot,
                           shared_store=shared_store)
            if not pending:
                if stop():
                    break
                if deadlines and not readbacks:
                    time.sleep(max(0.,min(.1,min(deadlines.values())-time.time())))
                continue
            wake = min((t for t in deadlines.values() if t > time.time()), default=None)
            timeout = max(0.,wake - time.time()) if wake is not None else None
            sample_delay = max(0.01, next_sample-time.monotonic())
            timeout = sample_delay if timeout is None else min(timeout, sample_delay)
            done, _ = wait(pending, timeout=timeout, return_when=FIRST_COMPLETED)
            for future in done:
                kind, pdb, source_kind = pending.pop(future)
                running[kind] -= 1
                try:
                    value = future.result()
                except (OSError, ValueError, RuntimeError) as error:
                    if kind not in ("cache", "network") or not (complete or isinstance(error, SourceValidationError)):
                        raise
                    pin = relations[pdb][0][4]
                    value = dict(pin, source=None, origin="source_validation_failed", source_error=str(error))
                    gap = root / "source_validation_attempts" / (pdb + "-v" + pin["revision"]) / "failure.json"
                    write_json(next_attempt(gap), dict(pdb=pdb, revision=pin["revision"], sites=sorted(sites[pdb]),
                                                       stage=kind, error=str(error), observed_utc=now()))
                if kind == 'delivery':
                    sid, origin = source_kind
                    delivering_sites.remove(sid)
                    if value is not None:
                        remember(sid, pdb, value)
                    finish_site(sid, origin)
                elif kind == 'screen':
                    sid, candidate, status = value
                    if status == 'PASS' and async_delivery:
                        readbacks.append((sid, candidate, source_kind, time.monotonic()))
                        metrics['export_queue_peak'] = max(metrics['export_queue_peak'],len(readbacks)+running['delivery'])
                        continue
                    if status == 'PASS':
                        with cpu_lease():
                            pair = publish_pair(root, sid, candidate, deliver_pair)
                        if pair is not None:
                            remember(sid, candidate, pair['verified_utc'])
                    finish_site(sid, source_kind)
                elif value is None or 'retry_due_epoch' in value:
                    for sid in sites[pdb]:
                        finish_site(sid, kind)
                    if value is not None:
                        deadlines[pdb] = value['retry_due_epoch']
                        metrics['released_retries'] += 1
                    queued_at.setdefault(pdb,time.monotonic())
                    cold[pdb] = None
                else:
                    resolved[pdb] = value
                    ready.extend(((*row[:4], value, *row[5:]), kind) for row in relations[pdb])

    metrics['delivery_capacity'] = export_bound if async_delivery else 0
    metrics['unfinished_cold'] = len(cold)
    metrics['pending_readbacks'] = len(readbacks)
    write_json(next_attempt(root / 'cost_history' / 'dispatch_metrics.json'), metrics)
    durable_json(root / 'dispatch_metrics.json', metrics)
    paused = bool(cache_pending or ready or cold)
    if not paused or complete:
        durable_json(root / 'resolved_sources.json', resolved)
    attempts_started = run_attempts()
    transfer_paths = [p.with_name('transfer.json') for p in attempts_started]
    transfers = [read_json(p) for p in transfer_paths if p.is_file()]
    unconfirmed = [p.parent / 'downloaded.cif.gz' for p in attempts_started
                   if not (p.parent / 'transfer.json').is_file()]
    technical = [read_json(p) for p in sorted(root.glob('by_site/*/deliveries/*.technical.json'))]
    for gap in technical:
        delivered.pop((gap['system_id'], gap['pdb']), None)
    refresh_first(force=True)
    first.clear()
    for event in sorted(delivered.values(), key=lambda event: (event['pair_verified_utc'], event['pdb'])):
        first.setdefault(event['system_id'], event)
    cost = dict(
        started_utc=start, finished_utc=now(), elapsed_s=round(time.monotonic()-clock,4), site_relations=len(jobs),
        distinct_pinned_files=distinct_pinned_files, snapshot_hits=snapshot_hits,
        cumulative_gets=sum(bool(t.get('http_started')) for t in transfers),
        cumulative_slot_queue_timeouts=sum(slot_wait_only(t) for t in transfers),
        cumulative_body_bytes=sum(t.get('bytes_received',0) for t in transfers),
        interrupted_attempts_with_unknown_traffic=len(attempts_started)-len(transfers),
        interrupted_partial_bytes_lower_bound=sum(p.stat().st_size for p in unconfirmed if p.is_file()),
        method_skips=sorted(p for p,s in resolved.items() if s['origin']=='method_outside_scope'),
        deferred_holo_sites=deferred_sites, deferred_exclusive_files=sorted(deferred_files),
        historical_cache_hits=sorted(p for p,s in resolved.items() if s['origin']=='historical_apo_fetch'),
        historical_archive_hits=sorted(p for p,s in resolved.items() if s['origin']=='historical_archive_source'),
        sources_still_missing=sorted(p for p,s in resolved.items() if not s['source']
                                     and s['origin'] not in {'method_outside_scope', 'holo_scope_deferred'}),
        verified_pairs=list(delivered.values()), first_by_site=first, paused=paused,
        pending_technical_deliveries=technical,
        source_validation_failures={p:s['source_error'] for p,s in resolved.items()
                                    if s['origin']=='source_validation_failed'})
    if shared_store is not None:
        cost['shared_fetch_root'] = str(shared_fetch_root)
        cost['shared_archive_hits'] = sorted(p for p,s in resolved.items()
                                            if s['origin']=='shared_archive_download')
    write_json(next_attempt(root / 'cost_history' / 'source_delivery_cost.json'), cost)
    durable_json(root / 'source_delivery_cost.json', cost)
    return not paused
