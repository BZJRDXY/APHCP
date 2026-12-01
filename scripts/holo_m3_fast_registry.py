"""Build an M3 registry on fast scratch and commit a verified copy to the data disk."""
from hashlib import sha256
import os
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory
from types import SimpleNamespace

from aphcp_control.registry import RegistryDiskReserve, connect, database, publish_registry, require_backup_space
from holo_archive_runtime import sync_path
from holo_m3_observations import append_increment
from holo_m3_register import execute, frozen_registry_root, read, require, seed_registry, sha, write


def copy_digest(source, target):
    """Copy to a new name, sync it, and return the digest of the input bytes."""
    digest = sha256()
    with source.open('rb') as src, target.open('xb') as dst:
        while chunk := src.read(8 << 20):
            digest.update(chunk)
            dst.write(chunk)
        dst.flush()
        os.fsync(dst.fileno())
    return digest.hexdigest()


def self_contained(path):
    require(path.is_file() and not path.is_symlink() and path.stat().st_size > 0 and
            not any(Path(str(path) + suffix).exists() for suffix in ('-wal', '-shm', '-journal')),
            'nvme_registry_not_a_closed_sqlite_file')


def phase_inputs(run, seed, manifest, evidence, chemistry, git_head, reviewed):
    files = [run/'phase_plan.json', manifest, evidence, chemistry, run/'frozen_catalog.json']
    if reviewed:
        files.extend((run/'frozen_staging.json', run/'review_results.json'))
    return {'seed': str(seed), 'git_head': git_head, 'files': {p.name: sha(p) for p in files}}


def finish_commit(run, target, staged, commit, *, verified=False):
    """Complete a prepared commit. Caller holds the increment's sole writer lease."""
    candidate = target if target.exists() else staged
    self_contained(candidate)
    if not verified:
        require(sha(candidate) == commit['sha256'], 'nvme_registry_commit_hash_differs')
    if candidate == staged:
        publish_registry(staged, target)
    else:
        sync_path(target.parent)
    staged.unlink(missing_ok=True)
    from holo_m3_increment import once
    if commit['registration'] is not None:
        once(run/'registration_receipt.json', commit['registration'])
    once(run/'catalog_receipt.json', commit['catalog'])
    return commit['catalog']


def fast_phase(a, root, run, seed, manifest, evidence, chemistry, reviewed):
    """Called with execute.lock held by run_pipeline. None selects ordinary registration."""
    target = database(frozen_registry_root(root, run, create=True))
    staged = target.with_name('.nvme-writeback.tmp')
    journal = run/'nvme_commit.json'
    args = SimpleNamespace(root=root, run=run, seed_run=seed, manifest=manifest,
                           git_head=a.git_head, jobs=a.jobs, review_only=False)
    if journal.is_file():
        commit = read(journal)
        require(phase_inputs(run, seed, manifest, evidence, chemistry, a.git_head, reviewed) == commit['inputs'],
                'nvme_registry_commit_inputs_differ')
        require(commit['catalog']['registry'] == str(target), 'nvme_registry_commit_target_differs')
        _, seed_hash = seed_registry(root, run, args)
        require(seed_hash == commit['catalog']['seed_sha256'], 'nvme_registry_commit_seed_differs')
        return finish_commit(run, target, staged, commit)
    # An unfinished phase from the ordinary writer stays on its original path.
    if target.exists() or not getattr(a, 'registry_scratch', None):
        return None
    require(not any((run/name).exists() for name in ('registration_receipt.json', 'catalog_receipt.json', 'phase_receipt.json')),
            'nvme_registry_missing_after_receipt')
    staged.unlink(missing_ok=True)  # A pre-commit copy is never authoritative.
    scratch = a.registry_scratch.resolve()
    if not scratch.is_dir():
        print('NVMe stage using ordinary registration: scratch unavailable', flush=True)
        return None

    source = database(frozen_registry_root(root, seed))
    self_contained(source)
    target.parent.mkdir(parents=True, exist_ok=True)
    require(scratch.stat().st_dev != target.parent.stat().st_dev, 'nvme_scratch_must_be_separate_filesystem')
    reserve = int(os.environ.get('APHCP_ROLLING_RESERVE_BYTES', '0'))
    size = source.stat().st_size
    try:
        require_backup_space(source, target)
        # Reserve for the work DB, its rollback journal and new rows.
        if shutil.disk_usage(scratch).free < reserve + 3*size:
            raise RegistryDiskReserve('nvme_work_db_and_journal_would_reach_disk_reserve')
    except RegistryDiskReserve as exc:
        print(f'NVMe stage using ordinary registration: {exc}', flush=True)
        return None

    with TemporaryDirectory(prefix=f'{run.name}-', dir=scratch) as temp:
        work = Path(temp)/target.name
        validated_seed = seed_registry(root, run, args, hasher=lambda p: copy_digest(p, work))
        require(sha(work) == validated_seed[1], 'nvme_seed_copy_hash_differs')
        with connect(work, readonly=True) as db:
            db.execute('PRAGMA mmap_size=536870912')
            require(db.execute('PRAGMA quick_check').fetchone()[0] == 'ok', 'nvme_seed_integrity_failed')
        registration = execute(args, work_db=work, validated_seed=validated_seed) if reviewed else None
        catalog = append_increment(root, run, seed, evidence, chemistry, a.git_head,
                                   work_db=work, validated_seed=validated_seed)
        self_contained(work)
        require_backup_space(work, target)
        result_hash = copy_digest(work, staged)
        require(sha(staged) == result_hash, 'nvme_registry_writeback_hash_differs')
        record = {'sha256': result_hash,
                  'inputs': phase_inputs(run, seed, manifest, evidence, chemistry, a.git_head, reviewed),
                  'registration': registration, 'catalog': catalog}
        sync_path(staged.parent)  # Persist the staged name before writing its recovery record.
        write(journal, record)
        return finish_commit(run, target, staged, record, verified=True)
