"""Frozen identities and on-disk layout for site-coordinate runs (Pro5000/Linux)."""
from collections import Counter
from contextlib import contextmanager
from functools import lru_cache
from threading import Event, Thread
from holo_archive_runtime import durable_json
from pathlib import Path

import hashlib
import json
import os
import re

from apo_c_pilot import read_json, sha, write_json


# Explicit wwPDB _exptl.method values. A missing or unfamiliar method needs the original.
_NON_XRAY = {'ELECTRON CRYSTALLOGRAPHY', 'ELECTRON MICROSCOPY', 'EPR', 'FIBER DIFFRACTION',
             'FLUORESCENCE TRANSFER', 'INFRARED SPECTROSCOPY', 'NEUTRON DIFFRACTION',
             'POWDER DIFFRACTION', 'SOLID-STATE NMR', 'SOLUTION NMR', 'SOLUTION SCATTERING', 'THEORETICAL MODEL'}


def outside_xray_scope(metadata):
    """Only skip when all reported methods are explicit and none is X-ray diffraction."""
    methods = [str((row or {}).get('method') or '').strip().upper() for row in metadata.get('exptl') or []]
    if methods:
        return all(m in _NON_XRAY for m in methods)
    entry = metadata.get('rcsb_entry_info') or {}
    return (str(entry.get('structure_determination_methodology')).lower() == 'integrative'
            and str(entry.get('experimental_method')).lower() == 'integrative')


def site_name(system_id):
    if not re.fullmatch(r'holo:[A-Za-z0-9]+:[A-Za-z0-9_-]+', system_id):
        raise ValueError(f'invalid Holo System ID: {system_id}')
    return system_id.replace(':', '_')


def site_path(root, system_id):
    return root / 'by_site' / site_name(system_id)


class CompleteCandidateTimeout(TimeoutError):
    reason = "COMPLETE_CANDIDATE_TIME_BUDGET"


def digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(',', ':')).encode()).hexdigest()


def route_path(root, case):
    directory = root / 'queries'
    file = directory / site_name(case['id']) / 'used.json'
    return file if file.is_file() else directory / case['pdb'] / 'used.json'


@contextmanager
def writer_lock(path):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open('a+b') as lock:
        if os.name == 'nt':
            import errno
            import msvcrt
            import time
            while True:
                try:
                    msvcrt.locking(lock.fileno(), msvcrt.LK_NBLCK, 1)
                    break
                except OSError as exc:
                    if exc.errno not in (errno.EACCES, errno.EAGAIN):
                        raise
                    time.sleep(0.05)
        else:
            import fcntl
            fcntl.flock(lock, fcntl.LOCK_EX)
        yield lock.fileno()


@contextmanager
def active_dispatch_time(registration, budget, original_start, clock):
    """Charge active work only. Reserve the next slice before starting it.

    The dispatch lock serializes readers. A killed worker may lose one prepaid
    slice, but waiting overnight does not use a new worker's remaining time.
    Old registrations without checkpoints keep their original time limit.
    """
    root = registration.parent
    path = root / "dispatch_time.json"
    fingerprint = sha(registration)
    if path.is_file():
        saved = read_json(path)
        if saved["registration_sha256"] != fingerprint:
            raise ValueError("dispatch time ledger belongs to another registration")
        used = saved["charged_seconds"]
        if not 0 <= used <= budget:
            raise ValueError("invalid active dispatch time ledger")
    else:
        used = max(0, clock.time() - original_start)
    if used >= budget:
        raise TimeoutError("registered dispatch time exhausted before continuing")
    start = clock.monotonic()
    stop = Event()
    errors = []

    expiry = clock.time() + budget - used

    def record(reserve):
        charged = min(budget, used + clock.monotonic() - start + reserve)
        durable_json(path, dict(registration_sha256=fingerprint,
                                charged_seconds=charged, active=bool(reserve), stop_epoch=expiry))

    def checkpoint():
        while not stop.wait(15):
            try:
                record(30)
            except OSError as error:
                errors.append(error)
                durable_json(root / "pause.request.json", {"reason": "time_accounting_failed"})
                break

    record(30)
    thread = Thread(target=checkpoint, daemon=True)
    thread.start()
    try:
        yield start - used
    finally:
        stop.set()
        thread.join()
        record(0)
    if errors:
        raise errors[0]


def complete_stop_epoch(root, registration):
    ledger = root / "dispatch_time.json"
    if not ledger.is_file():
        return registration["stop_epoch"]
    state = read_json(ledger)
    if state["registration_sha256"] != sha(root / "online_policy.json"):
        raise ValueError("complete time ledger belongs to another registration")
    return state["stop_epoch"]


def initialize(root, samples, meta, sources, prefilter):
    sites = {}
    counts = Counter(x['case']['pdb'] for x in samples)
    for entry in samples:
        case = entry['case']
        key, pdb = case['id'], case['pdb']
        if key in sites or key.split(':')[1] != pdb or case['identity']['pdb_id'] != pdb:
            raise ValueError(f'duplicate or inconsistent target {key}')
        route = read_json(route_path(root, case))
        if route['holo'] != pdb or route['accession'] != entry['accession'] or route.get('system_id', key) != key:
            raise ValueError(f'frozen query belongs to a different target: {key}')
        if counts[pdb] > 1 and route_path(root, case).parent.name == pdb:
            # Legacy queries can be shared only for the same mapped chain/ accession.
            if not any(m['struct_asym_id'] == case['identity']['binding_instances'][0][1]
                       for m in route['mapping']['mappings']):
                raise ValueError(f'no frozen query for receptor chain in {key}')
        sites[key] = dict(pdb=pdb, identity=case['identity'], qc=case['qc'], status=case['holo_status'],
                          accession=entry['accession'], route_sha256=sha(route_path(root, case)))
    frozen = {'sites': sites, 'metadata_sha256': digest(meta), 'source_manifest_sha256': digest(sources),
              'prefilter_domain': prefilter, 'catalog': read_json(root / 'run.json')['catalog'],
              'code_sha256': {name: sha(Path(__file__).with_name(name+'.py')) for name in
                              ('apo_c_site_run', 'apo_c_discovery_routes', 'apo_c_coordinate_screen', 'apo_c_science', 'apo_c_pair',
                               'apo_c_pilot', 'apo_c_union_triage', 'apo_c_autopilot', 'apo_c_triplet_regression', 'apo_c_site_fetch', 'apo_c_site_sources', 'holo_archive_runtime',
                               'verify_apo_c_coordinate_screen', 'verify_apo_c_autopilot', 'apo_c_use_decisions',
                                'apo_c_site_guard', 'apo_c_copy_route', 'apo_c_component_routes',
                               'apo_c_holo_reference', 'holo_v1_export', 'holo_source_mapping')}}
    if (admission := root / "holo_admission.json").is_file():
        gate = read_json(admission)
        outcomes = read_json(root / "discovery_outcomes.json")
        if (gate["catalog"] != frozen["catalog"]
                or gate["inputs_sha256"] != sha(root / "samples.json")
                or gate["role_reviews_sha256"] != read_json(root / "run.json").get("holo_role_review_sha256")
                or gate["sites"].keys() != outcomes.keys()
                or any(gate["sites"][key]["status"] != "READY_FOR_DISCOVERY"
                       or gate["sites"][key]["identity"] != spec["identity"] for key, spec in sites.items())):
            raise ValueError("ordinary Holo admission disagrees with the frozen inputs")
        frozen["holo_admission_sha256"] = sha(admission)
        frozen["discovery_outcomes_sha256"] = sha(root / "discovery_outcomes.json")
    if mode := read_json(root / "run.json").get("component_route"):
        frozen["component_route"] = mode
    if read_json(root / "run.json").get("route_complete_nearby_copies", False):
        frozen["route_complete_nearby_copies"] = True
    if read_json(root / "run.json").get("review_three_anchor_neighbor", False):
        frozen["review_three_anchor_neighbor"] = True
    if review_sha := read_json(root / 'run.json').get('holo_role_review_sha256'):
        frozen['holo_role_review_sha256'] = review_sha
    if read_json(root / 'run.json').get('review_peripheral_context'):
        frozen['review_peripheral_context'] = True
    if read_json(root / 'run.json').get('review_native_ends'):
        frozen['review_native_ends'] = True
    if read_json(root / 'run.json').get('review_deep_overlap'):
        frozen['review_deep_overlap'] = True
    if read_json(root / 'run.json').get('review_site_variants'):
        frozen['review_site_variants'] = True
    if read_json(root / 'run.json').get('review_candidate_conformers'):
        frozen['review_candidate_conformers'] = True
        frozen['code_sha256'].update({name: sha(Path(__file__).with_name(name + '.py')) for name in (
            'apo_c_complete_site', 'apo_c_complex_pilot', 'apo_c_target_scope',
            'apo_c_chain_equivalence', 'apo_c_local_alignment')})
    if read_json(root / 'run.json').get('review_peripheral_nonpolymer'):
        frozen['review_peripheral_nonpolymer'] = True
    if read_json(root / 'run.json').get('measure_closed_site'):
        frozen['measure_closed_site'] = True
        frozen['code_sha256']['apo_c_closed_site'] = sha(Path(__file__).with_name('apo_c_closed_site.py'))
    if read_json(root / 'run.json').get('compress_screen_evidence'):
        frozen['compress_screen_evidence'] = True
        frozen['code_sha256']['apo_c_screen_evidence'] = sha(Path(__file__).with_name('apo_c_screen_evidence.py'))
    if use_decisions := read_json(root / 'run.json').get('use_decisions'):
        frozen['use_decisions'] = use_decisions
    retry = int(os.getenv("APO_ASSEMBLY_RETRY_SECONDS", "0"))
    if not 0 <= retry <= 600:
        raise ValueError("invalid assembly retry duration")
    if retry:
        frozen["assembly_retry_seconds"] = retry
        frozen["code_sha256"]["apo_screen_holds"] = sha(Path(__file__).with_name("apo_screen_holds.py"))
    record = root / 'site_inputs.json'
    if record.exists():
        if read_json(record) != frozen:
            raise ValueError('frozen inputs or program changed; use a new run')
    else:
        # Never adopt legacy output written without a full target key.
        if any((root / n).exists() for n in ('screen','deliveries','ranking.json','delivery_audit.json')):
            raise ValueError('existing run has no site identity manifest; replay into a fresh output')
        write_json(record, frozen)
    for key, spec in sites.items():
        for name in ('screen', 'deliveries'):
            dest = site_path(root, key) / name
            dest.mkdir(parents=True, exist_ok=True)
            # PDB-only convenience paths exist solely when that identifier is unambiguous.
            if counts[spec['pdb']] == 1:
                alias = root / name / spec['pdb']
                alias.parent.mkdir(exist_ok=True)
                if not alias.is_symlink():
                    alias.symlink_to(os.path.relpath(dest, alias.parent), target_is_directory=True)
                if alias.resolve() != dest.resolve():
                    raise ValueError(f'incorrect site alias {alias}')
    return counts


@lru_cache(maxsize=64)
def query(root, system_id):
    entries = read_json(root / 'sample.json')
    case = next(x['case'] for x in entries if x['case']['id'] == system_id)
    return read_json(route_path(root, case))
