"""Resolve pinned originals once per run and screen each target as its file becomes available."""
from collections import defaultdict
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, ThreadPoolExecutor, wait
from multiprocessing import get_context
from pathlib import Path
from tempfile import TemporaryDirectory
import re
import time

from apo_c_autopilot import DownloadBudgetExceeded, fetch_candidate
from apo_c_site_sources import check_original, from_history, history_index
from apo_c_site_run import outside_xray_scope
from apo_c_pilot import next_attempt, now, read_json, sha, write_json
from holo_archive_runtime import Archive, durable_json


def fetch_one(root, pin, archive, limit, deadline, receipts=(), *, cache_only=False):
    pdb, rev = pin['pdb'], pin['revision']
    if not re.fullmatch('[A-Z0-9]{4}', pdb) or not re.fullmatch(r'\d+\.\d+', rev):
        raise ValueError('invalid frozen archive identity')
    store = root / 'pinned_fetch' / (pdb + '-v' + rev)
    store.mkdir(parents=True, exist_ok=True)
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
        return source

    permanent = None
    for history in sorted(store.glob('attempt-*/fetch/' + key)):
        old = read_json(history)
        if old['status'] == 'FETCHED':
            return adopt(history)
        if old.get('permanent') or old.get('request', {}).get('http_status') in (404, 410):
            permanent = history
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
        attempt = store / f'attempt-{number:03d}'
        attempt.mkdir(exist_ok=True)
        write_json(attempt / 'started.json', {'pdb':pdb,'revision':rev,'started_utc':now()})
        trace = {}

        def transport(url, max_bytes, seconds):
            trace.update(url=url, started_utc=now())
            with TemporaryDirectory(dir=attempt) as tmp:
                body = Path(tmp) / 'body.gz'
                try:
                    headers = archive.request(url, 'get', body, seconds, trace,
                                              deadline=time.monotonic()+seconds, max_bytes=max_bytes)
                    size = body.stat().st_size
                    declared = headers.get('content-length')
                    if (trace.get('http_status') != 200 or not size or size > max_bytes or
                            (declared is not None and int(declared) != size)):
                        raise DownloadBudgetExceeded('incomplete original or unexpected HTTP response', trace)
                    trace['declared_bytes'] = int(declared) if declared is not None else None
                    return body.read_bytes(), trace
                except OSError as error:
                    raise DownloadBudgetExceeded(str(error), trace) from error
                finally:
                    trace['bytes_received'] = trace.get('body_bytes', body.stat().st_size if body.exists() else 0)
                    trace['finished_utc'] = now()
                    durable_json(attempt / 'transfer.json', trace)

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


def screen_as_ready(root, jobs, workers, fetch_workers, limit, deadline, cache_runs=None, cache_before=None):
    screen, deliver_pair = validate_online_bundle()
    clock = time.monotonic()
    start = now()
    relations = defaultdict(list)
    for job in jobs:
        relations[job[2]].append(job)
    archive = Archive(root / 'fetch_slots', fetch_workers + 1, 1)
    wanted = {pdb: rows[0][4]['revision'] for pdb, rows in relations.items()
              if not rows[0][4].get('source') and not outside_xray_scope(rows[0][5])}
    historical = history_index(cache_runs or root.parent, wanted, root, cache_before)
    resolved, first, delivered = {}, {}, []
    # Use separate workers for network and coordinates. Never wait for one slow fetch to start other screens.
    with (ProcessPoolExecutor(workers, mp_context=get_context('spawn')) as measurements,
          ThreadPoolExecutor(fetch_workers) as networking,
          ThreadPoolExecutor(min(4, workers)) as cached_files):
        pending = {}
        # Submit available files directly so they cannot queue behind remote requests.
        for pdb, rows in relations.items():
            pin = rows[0][4]
            metadata = rows[0][5]['rcsb_accession_info']
            if rows[0][5].get('rcsb_id', pdb) != pdb or pin['pdb'] != pdb or pin['revision'] != f"{metadata['major_revision']}.{metadata['minor_revision']}":
                raise ValueError(f'metadata revision disagrees with frozen source: {pdb}')
            if outside_xray_scope(rows[0][5]):
                resolved[pdb] = dict(pin, source=None, origin='method_outside_scope', receipt=None)
                for row in rows:
                    pending[measurements.submit(screen, (*row[:4], resolved[pdb], *row[5:]))] = ('screen', pdb)
                continue
            receipts = historical.get(pdb, ())
            store = root / 'pinned_fetch' / (pdb + '-v' + pin['revision'])
            if pin.get('source') or receipts or store.is_dir():
                future = cached_files.submit(fetch_one, root, pin, archive, limit, deadline,
                                             receipts, cache_only=True)
            else:
                future = networking.submit(fetch_one, root, pin, archive, limit, deadline)
            pending[future] = ('source', pdb)
        while pending:
            done, _ = wait(pending, return_when=FIRST_COMPLETED)
            for future in done:
                kind, pdb = pending.pop(future)
                if kind == 'source':
                    source = future.result()
                    if source is None:
                        pin = relations[pdb][0][4]
                        download = networking.submit(fetch_one, root, pin, archive, limit, deadline)
                        pending[download] = ('source', pdb)
                        continue
                    resolved[pdb] = source
                    for row in relations[pdb]:
                        pending[measurements.submit(screen, (*row[:4], resolved[pdb], *row[5:]))] = ('screen', pdb)
                else:
                    sid, candidate, status = future.result()
                    if status == 'PASS':
                        pair = deliver_pair(root, sid, candidate)
                        event = dict(system_id=sid, pdb=candidate, pair_verified_utc=pair['verified_utc'],
                                     observed_this_invocation_s=round(time.monotonic()-clock,4))
                        delivered.append(event)
                        first.setdefault(sid, event)
    durable_json(root / 'resolved_sources.json', resolved)
    transfers = [read_json(p) for p in sorted((root / 'pinned_fetch').glob('*/attempt-*/transfer.json'))]
    attempts_started = list((root / 'pinned_fetch').glob('*/attempt-*/started.json'))
    cost = dict(
        started_utc=start, finished_utc=now(), elapsed_s=round(time.monotonic()-clock,4), site_relations=len(jobs),
        distinct_pinned_files=len(relations), snapshot_hits=sum(bool(r[0][4].get('source')) for r in relations.values()),
        cumulative_gets=sum(bool(t.get('http_started')) for t in transfers),
        cumulative_body_bytes=sum(t.get('bytes_received',0) for t in transfers),
        interrupted_attempts_with_unknown_traffic=len(attempts_started)-len(transfers),
        method_skips=sorted(p for p,s in resolved.items() if s['origin']=='method_outside_scope'),
        historical_cache_hits=sorted(p for p,s in resolved.items() if s['origin']=='historical_apo_fetch'),
        historical_archive_hits=sorted(p for p,s in resolved.items() if s['origin']=='historical_archive_source'),
        sources_still_missing=sorted(p for p,s in resolved.items() if not s['source'] and s['origin']!='method_outside_scope'),
        verified_pairs=delivered, first_by_site=first)
    write_json(next_attempt(root / 'cost_history' / 'source_delivery_cost.json'), cost)
    durable_json(root / 'source_delivery_cost.json', cost)
