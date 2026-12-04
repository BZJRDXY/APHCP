"""Bind historical OBSERVED Systems to the pinned, per-System M3 structural review."""
import hashlib
import json
import os
from pathlib import Path

from apo_c_pilot import read_json, sha


ROLE_ONLY = 'target_role_evidence_insufficient_or_conflicting'


def pinned(path, expected):
    body = path.read_bytes()
    if hashlib.sha256(body).hexdigest() != expected:
        raise ValueError(f'M3 observed review fingerprint differs: {path.name}')
    return json.loads(body)


def load_reviews():
    source = os.environ.get('APO_OBSERVED_RECEIPT')
    expected = os.environ.get('APO_OBSERVED_RECEIPT_SHA256')
    if not source and not expected:
        return {}, None
    if not source or not expected:
        raise ValueError('M3 review needs both receipt and fingerprint')
    path = Path(source)
    receipt = pinned(path, expected)
    if receipt['accepted'] is not True:
        raise ValueError('M3 observed review is incomplete')
    scope = pinned(path.with_name('frozen_scope.json'), receipt['frozen_scope_sha256'])
    parts = {v['name']:v for v in scope['parts']}
    summaries = receipt['parts']
    if len(parts) != len(summaries) or set(parts) != {p['part'] for p in summaries}:
        raise ValueError('M3 observed review partition mismatch')
    reviews = {}
    for summary in summaries:
        name = summary['part']
        directory = path.parent.parent / name
        members = pinned(directory/'manifest.json', parts[name]['manifest_sha256'])
        outcomes = pinned(directory/'outcomes.json', summary['outcomes_sha256'])
        by_id = {v['system_id']:v for v in outcomes}
        if len(by_id) != len(outcomes) or len(outcomes) != len(members):
            raise ValueError('M3 observed review membership mismatch')
        for m in members:
            sid = m['system_id']
            r = by_id.pop(sid)
            if sid in reviews or any(m[k]!=r[k] for k in ('pdb_id','revision','primary_class','prior_role')):
                raise ValueError('ambiguous M3 observed review')
            reviews[sid] = (m, r)
    if len(reviews) != receipt['scope']:
        raise ValueError('M3 observed review count differs')
    return reviews, expected


def observed_blockers(record, reviews):
    sid = record.get('system_id')
    if not reviews or sid not in reviews:
        return ['observed_structure_review_unavailable']
    member, result = reviews[sid]
    ident = record['identity']
    digest = hashlib.sha256(json.dumps(ident,ensure_ascii=False,sort_keys=True,separators=(',', ':')).encode()).hexdigest()
    files = record['files']
    if (sid != f"holo:{ident['pdb_id']}:{digest[:28]}" or
            (ident['pdb_id'],ident['revision'],ident['assembly'],ident['model_scope'],ident['source_sha256'],
             files['source_mmcif']['sha256'],files['system_cif']['sha256'],record['type']['primary_class']) !=
            (member['pdb_id'],member['revision'],member['assembly'],[member['source_model']],member['source_sha256'],
             member['source_sha256'],member['system_sha256'],member['primary_class'])):
        return ['observed_review_identity_mismatch']
    if result['status']!='REVIEW' or result['reasons']!=[ROLE_ONLY]:
        return ['observed_structure_review_deferred', *result['reasons']]
    return []
