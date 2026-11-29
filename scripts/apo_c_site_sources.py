from collections import defaultdict
from pathlib import Path
import re

import gemmi
from apo_c_pair import revision as original_revision
from apo_c_pilot import read_json, sha


# Fetch success receipts can be unversioned, versioned, or later successful retries.
_RECEIPT = re.compile(r'([A-Z0-9]{4})(?:\.v(\d+)-(\d+))?(?:\.retry\d+)?\.json')


def history_index(runs, wanted, current, before=None):
    """Index receipt names once. Read and verify only the requested pinned originals."""
    index = defaultdict(list)
    if not wanted:
        return index
    for run in sorted([*runs.glob('apo-*'), *runs.glob('holo-m2-*'), *runs.glob('holo-m3-*')]):
        if not run.is_dir() or run.resolve() == current.resolve():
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
