import json
import os
from types import SimpleNamespace

import pytest

import apo_c_complete_discovery as discovery
import apo_c_pilot as api
from apo_c_site_guard import matching_site_fact


def test_single_page_scoped_reuse_and_integrity(tmp_path, monkeypatch):
    tmp_path = tmp_path.resolve()
    scope = tmp_path / 'metadata'
    scope.mkdir()
    freeze = tmp_path / 'freeze.json'
    freeze.write_text('first')
    monkeypatch.setenv('APO_METADATA_BUDGET_ROOT', str(scope))
    monkeypatch.setenv('APO_FREEZE', str(freeze))
    calls = []

    def get(url, params, **kw):
        endpoint = api.requests.Request('GET', url, params=params).prepare().url
        calls.append(endpoint)
        return SimpleNamespace(status_code=200, content=b'{"total_count":1,"result_set":[{"identifier":"1AAA_1"}]}',
                               headers={}, url=endpoint)

    monkeypatch.setattr(api, 'metadata_get', get)
    root = tmp_path / 'actual'
    a = api.rcsb(root / 'a', 'P12345')
    b = api.rcsb(root / 'b', 'P12345')
    assert a['hits'] == b['hits'] and len(calls) == 1
    assert b['pages'][0]['origin_receipt_sha256']
    api.rcsb(root / 'c', 'P12346')
    assert len(calls) == 2
    (root / 'a/http/rcsb/P12345_0.json').write_text('{}')
    with pytest.raises(api.RcsbPageError):
        api.rcsb(root / 'd', 'P12345')
    assert api.rcsb(root / 'b', 'P12345') == b
    freeze.write_text('second')
    api.rcsb(root / 'e', 'P12345')
    assert len(calls) == 3
    for run in ('f', 'g'):
        api.rcsb_sequence(root / run, 'M' * 60)
    assert len(calls) == 5
    assert not api._complete_page(b'{"total_count":1001,"result_set":[]}')
    assert not api._complete_page(b'{"total_count":0,"result_set":[]}')


def test_transport_isolates_sessions(monkeypatch):
    monkeypatch.setenv('APO_METADATA_BUDGET_ROOT', '/test')
    used = []

    def get(session, url, **kw):
        assert not session.cookies
        session.cookies.set('test', 'x')
        used.append(session)

    monkeypatch.setattr(api.requests.Session, 'get', get)
    for _ in range(2):
        api.metadata_get(api._search_url)
    assert used[0] is used[1] and not used[0].cookies
    monkeypatch.setattr(api._http_local, 'pid', os.getpid() + 1)
    api.metadata_get(api._search_url)
    assert used[-1] is not used[0]


def test_ambiguous_exact_sequence_does_not_stall_window(tmp_path, monkeypatch):
    calls = []

    def query(*args):
        calls.append(1)
        raise ValueError("exact search requires an unambiguous deposited protein sequence")

    monkeypatch.setattr(discovery, 'discover_complete', query)
    for _ in range(2):
        result = discovery.discover_site(tmp_path, 'initial', 'holo:1ABC:abc', lambda: False)[1]
        assert result['status'] == 'REQUIRED_CHAIN_MAPPING_UNRESOLVED' and not result['entities']
    assert len(calls) == 1


def test_shared_anchors_roundtrip():
    point = ['A', '123', 'GLY']
    fact = dict(id='test', apo='candidate', evidence={}, footprint=[point], anchors=[point])
    result = matching_site_fact([fact], 'candidate', [dict(author_chain='A', author_seq='123',
        component='GLY', same_residue_component=True, observed_positive_heavy_atoms=1)])
    assert result['shared_anchors'] == [point] and json.loads(json.dumps(result)) == result
