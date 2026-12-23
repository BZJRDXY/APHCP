'''Restore fixed Restic snapshots into independent directories and verify complete file sets.'''
import argparse
import hashlib
import json
import os
from pathlib import Path, PurePosixPath
import re
import shutil
import stat
import subprocess
import sys
import tempfile


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(path):
    h = hashlib.sha256()
    with path.open('rb') as stream:
        for chunk in iter(lambda: stream.read(4 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


def unique(items):
    obj = dict(items)
    require(len(obj) == len(items), 'duplicate JSON key')
    return obj


def valid_id(value):
    return isinstance(value, str) and re.fullmatch('[a-f0-9]{64}', value)


def load(path, pin):
    raw = path.read_bytes()
    require(hashlib.sha256(raw).hexdigest() == pin, 'inventory fingerprint mismatch')
    data = json.loads(raw, object_pairs_hook=unique)
    require(data['format'] == 1 and valid_id(data['repository']), 'invalid inventory')
    snapshots = data['snapshots']
    require(isinstance(snapshots, dict) and snapshots, 'empty inventory')
    ids = set()
    for name, scope in snapshots.items():
        require(re.fullmatch('[a-z][a-z0-9_-]*', name), 'invalid scope')
        require(valid_id(scope['id']) and scope['id'] not in ids, 'duplicate or invalid snapshot')
        ids.add(scope['id'])
        pins = {}
        for key, (sha, size) in scope['files'].items():
            p = PurePosixPath(key)
            require(p.parts and not p.is_absolute() and str(p) == key and '..' not in p.parts
                    and not any(ch in key for ch in ('\\', ':', '\x00')), 'invalid member path')
            require(valid_id(sha) and type(size) is int and size >= 0, 'invalid file metadata')
            pins['/' + key] = sha
        stamp = hashlib.sha256(json.dumps(pins, sort_keys=True, separators=(',', ':')).encode()).hexdigest()
        require(pins and stamp == scope['stamp'], 'invalid scope stamp: ' + name)
    return data


def verify(root, scope):
    require(not root.is_symlink() and root.is_dir(), 'missing or linked scope: ' + str(root))
    expected = scope['files']
    seen = set()
    total = 0

    def fail(exc):
        raise exc

    for base, dirs, files in os.walk(root, onerror=fail):
        for name in dirs:
            require(not (Path(base) / name).is_symlink(), 'directory link: ' + name)
        for name in files:
            member = Path(base) / name
            key = member.relative_to(root).as_posix()
            require(key in expected and key not in seen, 'unexpected file: ' + key)
            st = member.lstat()
            require(stat.S_ISREG(st.st_mode), 'not regular: ' + key)
            sha, size = expected[key]
            require(st.st_size == size and digest(member) == sha, 'content mismatch: ' + key)
            seen.add(key)
            total += size
    missing = expected.keys() - seen
    if missing:
        raise ValueError(f'{len(missing)} files missing; first: {min(missing)}')
    return dict(files=len(seen), bytes=total, snapshot=scope['id'], stamp=scope['stamp'])


def restic(*args):
    return subprocess.check_output(['restic', *args])


def check_repository(data, names, call=restic):
    require(json.loads(call('cat', 'config'))['id'] == data['repository'], 'wrong repository')
    found = {item['id'] for item in json.loads(call('snapshots', '--json'))}
    missing = [name for name in names if data['snapshots'][name]['id'] not in found]
    require(not missing, 'missing snapshots: ' + ','.join(missing))


def restore(root, data, names, call=restic):
    import fcntl
    require(root.is_absolute() and root.resolve() == root and root != Path('/'), 'need real absolute target')
    check_repository(data, names, call)
    root.mkdir(mode=0o700, exist_ok=True)
    info = root.stat()
    require(info.st_uid == os.getuid() and not info.st_mode & 0o077, 'target must be private (0700)')
    fd = os.open(root, os.O_RDONLY | os.O_DIRECTORY | os.O_NOFOLLOW)
    try:
        fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
        return restore_locked(root, data, names, call)
    finally:
        os.close(fd)


def restore_locked(root, data, names, call):
    results = {}
    pending = []
    for name in names:
        target = root / name
        if os.path.lexists(target):
            results[name] = verify(target, data['snapshots'][name])
        else:
            pending.append(name)
    need = sum(size for key in pending for _, size in data['snapshots'][key]['files'].values())
    require(shutil.disk_usage(root).free >= need, 'not enough space for missing snapshots')
    for key in pending:
        scope = data['snapshots'][key]
        target = root / key
        temp = Path(tempfile.mkdtemp(dir=root, prefix='.' + key + '-incomplete-'))
        print('Restoring into fresh directory:', temp, file=sys.stderr, flush=True)
        call('restore', scope['id'], '--target', str(temp), '--verify')
        results[key] = verify(temp, scope)
        require(not os.path.lexists(target), 'target appeared during restore')
        temp.rename(target)
    return results


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('action', choices=('plan','preflight','verify','restore'))
    p.add_argument('inventory', type=Path)
    p.add_argument('sha256', help='trusted SHA-256 of the inventory')
    p.add_argument('--target', type=Path)
    p.add_argument('--only', nargs='+', help='scope names, default all')
    args = p.parse_args()
    data = load(args.inventory, args.sha256)
    scopes = data['snapshots']
    names = args.only or list(scopes)
    require(len(names) == len(set(names)) and set(names) <= scopes.keys(), 'unknown or repeated scope')
    if args.action in ('plan','preflight'):
        if args.action == 'preflight':
            check_repository(data, names)
        result = {name: dict(snapshot=scopes[name]['id'], files=len(scopes[name]['files']),
                             bytes=sum(s for _,s in scopes[name]['files'].values())) for name in names}
    else:
        root = args.target
        require(root and root.is_absolute() and root.resolve() == root, 'use --target with a real absolute path')
        if args.action == 'verify':
            result = {k: verify(root / k, scopes[k]) for k in names}
        else:
            result = restore(root, data, names)
    print(json.dumps(dict(action=args.action, scopes=result, files=sum(x['files'] for x in result.values()),
                          bytes=sum(x['bytes'] for x in result.values())), sort_keys=True))


if __name__ == '__main__':
    main()
