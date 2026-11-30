"""Resolve pinned originals once per run and screen each target as its file becomes available."""
from collections import defaultdict, deque
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, ThreadPoolExecutor, wait
from datetime import datetime
from multiprocessing import get_context
from pathlib import Path
import re
import shutil
import time

from apo_c_autopilot import DownloadBudgetExceeded, fetch_candidate
from apo_c_site_sources import check_original, from_history, history_index, sealed_source_receipts
from apo_c_site_run import outside_xray_scope, writer_lock
from apo_c_pilot import next_attempt, now, read_json, sha, write_json
from holo_archive_runtime import Archive, durable_json, sync_path


def fetch_one(root, pin, archive, limit, deadline, receipts=(), *, cache_only=False, pause=None):
    pdb, rev = pin['pdb'], pin['revision']
    if not re.fullmatch('[A-Z0-9]{4}', pdb) or not re.fullmatch(r'\d+\.\d+', rev):
        raise ValueError('invalid frozen archive identity')
    store = root / 'pinned_fetch' / (pdb + '-v' + rev)
    store.mkdir(parents=True, exist_ok=True)
    with writer_lock(store / '.fetch.lock') as lease_fd:
        return fetch_locked(pin, store, archive, limit, deadline, receipts, cache_only, pause, lease_fd)


def fetch_locked(pin, store, archive, limit, deadline, receipts, cache_only, pause, lease_fd):
    pdb, rev = pin['pdb'], pin['revision']
    proof = store / 'source.json'

    def check(source):
        check_original(pin, source['source'])
        if source.get('origin') == 'historical_apo_fetch' and sha(Path(source['receipt'])) != source['receipt_sha256']:
            raise ValueError(f'historical receipt changed for {pdb}')
        return source

    if pin.get('source'):
        return check(pin)
    if proof.exists():
        return check(read_json(proof))

    key = f'{pdb}.v{rev.replace(".", "-")}.json'
    # The FETCHED receipt can survive a stop before the source manifest is published.
    def adopt(receipt):
        row = read_json(receipt)
        if row.get('status') != 'FETCHED' or row.get('revision') != rev:
            raise ValueError(f'incorrect fetch receipt for {pdb} v{rev}')
        source = dict(pin, source=[row['path'],row['sha256'],row['bytes'],rev],
                      origin='archive_download',receipt=str(receipt))
        if pin.get('expected_sha256') and pin['expected_sha256'] != row['sha256']:
            raise ValueError(f'pinned checksum differs for {pdb} v{rev}')
        check(source)
        write_json(proof, source)
        (receipt.parents[1] / 'downloaded.cif.gz').unlink(missing_ok=True)
        return source

    permanent = None
    for history in sorted(store.glob('attempt-*/fetch/' + key)):
        old = read_json(history)
        if old['status'] == 'FETCHED':
            return adopt(history)
        if old.get('permanent') or old.get('request', {}).get('http_status') in (404, 410):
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
    used = len(list(store.glob('attempt-*/started.json')))
    for number in range(used + 1, limit + 1):
        if pause is not None and pause():
            return None
        attempt = store / f'attempt-{number:03d}'
        attempt.mkdir(exist_ok=True)
        write_json(attempt / 'started.json', {'pdb':pdb,'revision':rev,'started_utc':now()})
        trace = {}

        def transport(url, max_bytes, seconds):
            trace.update(url=url, started_utc=now())
            body = attempt / 'downloaded.cif.gz'
            try:
                headers = archive.request(url, 'get', body, seconds, trace,
                                          deadline=time.monotonic()+seconds, max_bytes=max_bytes,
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
        if read_json(receipt).get('permanent') or trace.get('http_status') in (404,410):
            break
        if number < limit:
            time.sleep(min(number, 3))
    return dict(pin, source=None, origin='fetch_incomplete', receipt=str(store))


def validate_online_bundle():
    """Fail before writing a run when the online screening bundle is incomplete."""
    try:
        from apo_c_coordinate_screen import screen
        from verify_apo_c_coordinate_screen import deliver_pair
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


def publish_pair(root, sid, pdb, deliver_pair):
    folder = root / 'by_site' / sid.replace(':', '_')
    rejected = folder / 'deliveries' / (pdb + '.rejected.json')
    fingerprint = sha(folder / 'screen' / pdb / 'screen.json')
    if rejected.is_file() and read_json(rejected).get('screen_sha256') == fingerprint:
        return None
    try:
        return deliver_pair(root, sid, pdb)
    except DeliveryGeometryRejected as error:
        durable_json(rejected, dict(system_id=sid, pdb=pdb, screen_sha256=fingerprint,
                                   reason=str(error), rejected_utc=now()))
        return None


def screen_as_ready(root, jobs, workers, fetch_workers, limit, deadline, cache_runs=None, cache_before=None,
                    *, catalog=None, pause=None, priority=True, started_utc=None):
    screen, deliver_pair = validate_online_bundle()
    clock, start = time.monotonic(), now()
    start_epoch = datetime.fromisoformat(started_utc or start).timestamp()
    stop = pause or (lambda: False)
    relations = defaultdict(list)
    for job in jobs:
        relations[job[2]].append(job)
    sites = {pdb: {job[1] for job in rows} for pdb, rows in relations.items()}
    archive = Archive(root / 'fetch_slots', fetch_workers + 1, 1)
    wanted = {}
    cache_pending, ready = deque(), deque()
    local_work = defaultdict(int)
    resolved, first, delivered = {}, {}, {}

    def remember(sid, pdb, stamp):
        event = dict(system_id=sid, pdb=pdb, pair_verified_utc=stamp,
                     observed_this_invocation_s=round(time.monotonic()-clock, 4),
                     seconds_since_run_start=round(datetime.fromisoformat(stamp).timestamp()-start_epoch, 4))
        delivered[sid, pdb] = event
        if sid not in first or (stamp, pdb) < (first[sid]['pair_verified_utc'], first[sid]['pdb']):
            first[sid] = event

    for f in root.glob('by_site/*/deliveries/*.verified.json'):
        receipt = read_json(f)
        sid, pdb = receipt['system_id'], receipt['pdb']
        if sid in sites.get(pdb, ()):
            pattern = f'by_site/{sid.replace(":", "_")}/screen/{pdb}/screen.json'
            screen_path = root / pattern
            if screen_path.is_file() and sha(screen_path) == receipt['screen_sha256']:
                remember(sid, pdb, receipt['verified_utc'])

    for pdb, rows in relations.items():
        pin, row = rows[0][4:6]
        metadata = row['rcsb_accession_info']
        if row.get('rcsb_id', pdb) != pdb or pin['pdb'] != pdb or pin['revision'] != f"{metadata['major_revision']}.{metadata['minor_revision']}":
            raise ValueError(f'metadata revision disagrees with frozen source: {pdb}')
        if outside_xray_scope(row):
            resolved[pdb] = dict(pin, source=None, origin='method_outside_scope', receipt=None)
            ready.extend(((*job[:4], resolved[pdb], *job[5:]), 'scope') for job in rows)
        else:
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
    with (ProcessPoolExecutor(workers, mp_context=get_context('spawn')) as measurements,
          ThreadPoolExecutor(fetch_workers) as networking,
          ThreadPoolExecutor(min(4, workers)) as cached_files):
        pending = {}
        cold = {}
        active = defaultdict(int)
        order = {pdb: i for i, pdb in enumerate(relations)}
        running = defaultdict(int)

        def submit(pool, method, kind, pdb, *args, source_kind=None, **kwargs):
            pending[pool.submit(method, *args, **kwargs)] = (kind, pdb, source_kind)
            running[kind] += 1

        def next_cold():
            if not priority:
                if cache_pending or running['cache'] or any(local_work.values()):
                    return None
                return min(cold, key=order.__getitem__)
            # Dict preserves the original cross-site wave order. Lower the priority
            # only once every consuming site has a verified first delivery.
            fallback, supplemental = None, None
            waiting_local = False
            for pdb in sorted(cold, key=order.__getitem__):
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

        while pending or cache_pending or ready or cold:
            if not stop():
                while ready and running['screen'] < workers:
                    job, source_kind = ready.popleft()
                    submit(measurements, screen, 'screen', job[2], job, source_kind=source_kind)
                while cache_pending and running['cache'] < min(4, workers):
                    pdb = cache_pending.popleft()
                    refs = tuple(sealed.get(pdb, ())) + tuple(historical.get(pdb, ()))
                    submit(cached_files, fetch_one, 'cache', pdb, root, relations[pdb][0][4],
                           archive, limit, deadline, refs, cache_only=True)
                # An uncovered site can take a slot as soon as its own local
                # work finishes, while other sites keep screening cached files.
                while cold and running['network'] < fetch_workers:
                    pdb = next_cold()
                    if pdb is None:
                        break
                    cold.pop(pdb)
                    for sid in sites[pdb]:
                        active[sid] += 1
                    submit(networking, fetch_one, 'network', pdb, root, relations[pdb][0][4],
                           archive, limit, deadline, pause=stop)
            if not pending:
                if stop():
                    break
                continue
            done, _ = wait(pending, return_when=FIRST_COMPLETED)
            for future in done:
                kind, pdb, source_kind = pending.pop(future)
                running[kind] -= 1
                value = future.result()
                if kind == 'screen':
                    sid, candidate, status = value
                    if status == 'PASS':
                        pair = publish_pair(root, sid, candidate, deliver_pair)
                        if pair is not None:
                            remember(sid, candidate, pair['verified_utc'])
                    if source_kind == 'cache':
                        local_work[sid] -= 1
                    elif source_kind == 'network':
                        active[sid] -= 1
                elif value is None:
                    for sid in sites[pdb]:
                        if kind == 'cache':
                            local_work[sid] -= 1
                        else:
                            active[sid] -= 1
                    cold[pdb] = None
                else:
                    resolved[pdb] = value
                    ready.extend(((*row[:4], value, *row[5:]), kind) for row in relations[pdb])

    paused = bool(cache_pending or ready or cold)
    if not paused:
        durable_json(root / 'resolved_sources.json', resolved)
    transfers = [read_json(p) for p in sorted((root / 'pinned_fetch').glob('*/attempt-*/transfer.json'))]
    attempts_started = list((root / 'pinned_fetch').glob('*/attempt-*/started.json'))
    unconfirmed = [p.parent / 'downloaded.cif.gz' for p in attempts_started
                   if not (p.parent / 'transfer.json').is_file()]
    cost = dict(
        started_utc=start, finished_utc=now(), elapsed_s=round(time.monotonic()-clock,4), site_relations=len(jobs),
        distinct_pinned_files=len(relations), snapshot_hits=sum(bool(r[0][4].get('source')) for r in relations.values()),
        cumulative_gets=sum(bool(t.get('http_started')) for t in transfers),
        cumulative_body_bytes=sum(t.get('bytes_received',0) for t in transfers),
        interrupted_attempts_with_unknown_traffic=len(attempts_started)-len(transfers),
        interrupted_partial_bytes_lower_bound=sum(p.stat().st_size for p in unconfirmed if p.is_file()),
        method_skips=sorted(p for p,s in resolved.items() if s['origin']=='method_outside_scope'),
        historical_cache_hits=sorted(p for p,s in resolved.items() if s['origin']=='historical_apo_fetch'),
        historical_archive_hits=sorted(p for p,s in resolved.items() if s['origin']=='historical_archive_source'),
        sources_still_missing=sorted(p for p,s in resolved.items() if not s['source'] and s['origin']!='method_outside_scope'),
        verified_pairs=list(delivered.values()), first_by_site=first, paused=paused)
    write_json(next_attempt(root / 'cost_history' / 'source_delivery_cost.json'), cost)
    durable_json(root / 'source_delivery_cost.json', cost)
    return not paused
