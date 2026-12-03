from collections import defaultdict
from pathlib import Path
import re
import sqlite3

import gemmi
from apo_c_pair import revision as original_revision
from apo_c_pilot import read_json, sha


# Fetch success receipts can be unversioned, versioned, or later successful retries.
_RECEIPT = re.compile(r'([A-Z0-9]{4})(?:\.v(\d+)-(\d+))?(?:\.retry\d+)?\.json')


def history_index(runs, wanted, current, before=None, *, allowed_holo=None):
    """Index receipt names once. Read and verify only the requested pinned originals."""
    index = defaultdict(list)
    if not wanted:
        return index
    for run in sorted([*runs.glob('apo-*'), *runs.glob('holo-m2-*'), *runs.glob('holo-m3-*')]):
        if not run.is_dir() or run.resolve() == current.resolve():
            continue
        if run.name.startswith('holo-') and allowed_holo is not None and run.name not in allowed_holo:
            continue
        directories = [run / 'fetch', *run.glob('shard-*/fetch'), *run.glob('incoming/*/fetch'),
                       *run.glob('pinned_fetch/*/attempt-*/fetch'), run / 'source_proofs', *run.glob('shard-*/source_proofs')]
        for directory in directories:
            if not directory.is_dir():
                continue
            for receipt in sorted(directory.glob('*.json')):
                match = _RECEIPT.fullmatch(receipt.name)
                if not match or match[1] not in wanted:
                    continue
                if match[2] and f'{match[2]}.{match[3]}' != wanted[match[1]]:
                    continue
                if before is not None and receipt.stat().st_mtime > before:
                    continue
                index[match[1]].append(receipt)
    return index


def sealed_source_receipts(catalog, wanted, before=None):
    """Resolve fixed source locators through the sealed registry's object index."""
    by_key = {f'wwpdb:{pdb}:{rev}': pdb for pdb, rev in wanted.items()}
    receipts = defaultdict(list)
    keys = sorted(by_key)
    with sqlite3.connect(Path(catalog).resolve().as_uri() + '?mode=ro&immutable=1', uri=True) as db:
        for start in range(0, len(keys), 128):
            group = keys[start:start + 128]
            placeholders = ','.join('?' for _ in group)
            hits = db.execute(
                "SELECT object_id, output_uri FROM run_item WHERE stage='FIXED_SOURCE' "
                f"AND status='PASS' AND object_id IN ({placeholders}) ORDER BY object_id, output_uri", group
            )
            for key, uri in hits:
                if not uri:
                    continue
                raw = Path(uri)
                pdb = by_key[key]
                if not raw.is_absolute() or raw.parent.name != 'raw':
                    continue
                proof = raw.parents[1] / 'source_proofs' / (pdb + '.json')
                try:
                    if before is not None and max(raw.stat().st_mtime, proof.stat().st_mtime) > before:
                        continue
                    row = read_json(proof)
                    if (row.get('relative_path') and proof not in receipts[pdb] and
                            (proof.parents[1] / row['relative_path']).resolve() == raw.resolve()):
                        receipts[pdb].append(proof)
                except (OSError, ValueError, TypeError):
                    # A stale locator does not prevent the remaining sources from resolving.
                    continue
    return receipts


def check_original(pin, original):
    path, checksum, size, version = original
    path = Path(path)
    if (version != pin['revision'] or not re.fullmatch('[0-9a-f]{64}', checksum)
            or not size or size != path.stat().st_size or sha(path) != checksum
            or (pin.get('expected_sha256') and pin['expected_sha256'] != checksum)
            or original_revision(gemmi.cif.read(str(path)).sole_block(), pin['pdb'])[0] != version):
        raise ValueError(f"invalid fixed original for {pin['pdb']} v{pin['revision']}")


def from_history(pin, receipts):
    rejected = []
    for receipt in receipts:
        try:
            row = read_json(receipt)
            if row.get('status') == 'FETCHED':
                if row.get('revision') != pin['revision']:
                    continue
                original = [row['path'], row['sha256'], row['bytes'], row['revision']]
                origin = 'historical_apo_fetch'
            elif row.get('identity', {}).get('revision') == pin['revision'] and row.get('relative_path'):
                if (row.get('status') != 'PASS' or row.get('gzip_crc') != 'PASS'
                        or row['identity'].get('pdb_id') != pin['pdb'] or row.get('observed_revision') != pin['revision']):
                    continue
                path = receipt.parent.parent / row['relative_path']
                original = [str(path), row['sha256'], row['bytes'], row['identity']['revision']]
                origin = 'historical_archive_source'
            else:
                continue
            check_original(pin, original)
            return dict(pin, source=original, origin=origin, receipt=str(receipt),
                        receipt_sha256=sha(receipt)), rejected
        except (KeyError, TypeError, ValueError, RuntimeError, OSError) as error:
            rejected.append({'receipt': str(receipt), 'error': str(error)})
    return None, rejected

def verified_fixed_source_receipts(receipts, data_root):
    """Check sealed catalog locators before trusting their immutable raw paths."""
    accepted, rejected = [], []
    runs = (data_root / "runs").resolve()
    for path in receipts:
        try:
            proof = path.resolve(strict=True)
            origin = proof.parents[1]
            if origin.parent != runs or not origin.name.startswith(("holo-m2-", "holo-m3-")):
                raise ValueError("proof outside fixed Holo Run storage")
            row = read_json(proof)
            raw = (origin / row["relative_path"]).resolve(strict=True)
            if raw.parent != origin / "raw" or not raw.name.endswith(".cif.gz"):
                raise ValueError("source outside its fixed raw directory")
            if row.get("status") != "PASS" or row.get("gzip_crc") != "PASS":
                raise ValueError("fixed source proof or Gzip verification failed")
            accepted.append(proof)
        except (OSError, ValueError, KeyError, TypeError) as error:
            rejected.append({"receipt": str(path), "error": str(error)})
    return accepted, rejected


def resolve_local_sources(root, sources, metadata, catalog, *, workers=4, cache_runs=None, before=None):
    """Use the pinned source, the sealed registry, or explicit trusted cache receipts."""
    from concurrent.futures import ThreadPoolExecutor
    from time import monotonic
    from apo_c_site_run import outside_xray_scope

    start = monotonic()
    wanted = {}
    for pdb, pin in sources.items():
        row = metadata[pdb]
        info = row["rcsb_accession_info"]
        if (row.get("rcsb_id", pdb) != pdb or pin["pdb"] != pdb
                or pin["revision"] != f'{info["major_revision"]}.{info["minor_revision"]}'):
            raise ValueError(f"metadata revision disagrees with frozen source: {pdb}")
        if not outside_xray_scope(row) and not pin.get("source"):
            wanted[pdb] = pin["revision"]
    catalog = Path(catalog).resolve(strict=True)
    data_root = catalog.parents[3]
    sealed = sealed_source_receipts(catalog, wanted, before)
    historic = history_index(cache_runs, wanted, root, before, allowed_holo=set()) if cache_runs else {}

    def resolve(pdb):
        pin = sources[pdb]
        if outside_xray_scope(metadata[pdb]):
            return pdb, pin, {"status": "METHOD_OUTSIDE_SCOPE"}
        if original := pin.get("source"):
            check_original(pin, original)
            return pdb, pin, {"status": "FROZEN_PIN_VERIFIED"}
        locators, rejected = verified_fixed_source_receipts(sealed.get(pdb, ()), data_root)
        match, bad = from_history(pin, locators)
        rejected.extend(bad)
        status = "SEALED_FIXED_SOURCE_MATCH"
        if match is None and pdb in historic:
            match, bad = from_history(pin, historic[pdb])
            rejected.extend(bad)
            status = "APPROVED_HISTORICAL_SOURCE_MATCH"
        detail = {"status": status if match else "PINNED_ORIGINAL_UNAVAILABLE",
                  "required_revision": pin["revision"], "rejected_receipts": rejected}
        if match:
            detail.update(receipt=match["receipt"], receipt_sha256=match["receipt_sha256"],
                          source_sha256=match["source"][1])
        return pdb, match or pin, detail

    with ThreadPoolExecutor(max_workers=min(4, workers)) as pool:
        rows = list(pool.map(resolve, sources))
    return ({pdb: pin for pdb, pin, _ in rows}, {pdb: detail for pdb, _, detail in rows},
            monotonic() - start)
