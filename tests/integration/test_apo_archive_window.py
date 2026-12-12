from pathlib import Path
import pytest

import apo_archive_window as archive
from holo_archive_runtime import durable_json


def fixture(root, monkeypatch):
    part = 'part_000001'
    window = root / part
    path = window / 'ordinary/http/response.json'
    path.parent.mkdir(parents=True)
    (root / 'queue').mkdir()
    durable_json(path, {'value': 'abcdef' * 2000})
    durable_json(root / 'queue' / f'{part}.json', {'pointer_sha256': 'test'})
    monkeypatch.setattr(archive, 'reopen', lambda *args: 'fingerprint')
    return part, path, root / 'archives' / part


def test_roundtrip_and_damage(tmp_path, monkeypatch):
    part, path, folder = fixture(tmp_path, monkeypatch)
    initial = path.read_bytes()
    result = archive.archive_window(tmp_path, part)
    assert not path.exists()
    assert archive.archive_window(tmp_path, part) == result
    assert archive.restore(folder, path.parents[2], result) == 1
    assert path.read_bytes() == initial
    path.write_bytes(b"newer")
    with pytest.raises(ValueError, match="overwrite"):
        archive.restore(folder, path.parents[2], result)
    assert path.read_bytes() == b"newer"
    for leaf in ('support.zip', 'members.json'):
        q = folder / leaf
        data = q.read_bytes()
        q.unlink()
        with pytest.raises(FileNotFoundError):
            archive.restore(folder, tmp_path, result)
        q.write_bytes(data[:-1])
        with pytest.raises(ValueError, match="fingerprint"):
            archive.restore(folder, tmp_path, result)
        q.write_bytes(data)
    forged = archive.read_json(folder / 'members.json')
    forged['ordinary/http/response.json']['sha256'] = '0' * 64
    durable_json(folder / 'members.json', forged)
    changed = dict(result, index_sha256=archive.sha(folder / 'members.json'))
    with pytest.raises(ValueError, match="checksum"):
        archive.restore(folder, tmp_path, changed)


def test_unpublished_removal_rolls_back(tmp_path, monkeypatch):
    part, path, folder = fixture(tmp_path, monkeypatch)
    data = path.read_bytes()

    def reopen(*args):
        if not path.exists():
            raise RuntimeError("unreadable")
        return 'fingerprint'

    monkeypatch.setattr(archive, 'reopen', reopen)
    with pytest.raises(RuntimeError, match='unreadable'):
        archive.archive_window(tmp_path, part)
    assert path.read_bytes() == data
    assert (folder / 'prepared.json').is_file()
    assert not (folder / 'complete.json').exists()
    monkeypatch.setattr(archive, 'reopen', lambda *args: 'fingerprint')
    assert archive.archive_window(tmp_path, part)['members'] == 1


def test_interrupted_after_cutover(tmp_path, monkeypatch):
    part, path, folder = fixture(tmp_path, monkeypatch)
    data = path.read_bytes()
    original = Path.unlink

    def interrupted(p, *args, **kwargs):
        if 'quarantine' in p.parts:
            raise RuntimeError('interrupted')
        return original(p, *args, **kwargs)

    with monkeypatch.context() as m:
        m.setattr(Path, 'unlink', interrupted)
        with pytest.raises(RuntimeError, match="interrupted"):
            archive.archive_window(tmp_path, part)
    assert (folder / 'verified.json').exists()
    assert not (folder / 'complete.json').exists()
    result = archive.archive_window(tmp_path, part)
    assert archive.restore(folder, path.parents[2], result) == 1
    assert path.read_bytes() == data


def test_path_guard(tmp_path):
    for name in ("ordinary/http/../../bad.json", "ordinary/by_site/entry.json", "/tmp/archive.json"):
        with pytest.raises(ValueError):
            archive.member_path(tmp_path, name)
