"""Exercise the fast work DB and rolling receipt recovery on tiny isolated databases."""
import argparse
from pathlib import Path
import os
import signal
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
import time
from types import SimpleNamespace
from unittest.mock import patch

from aphcp_control.registry import RegistryDiskReserve, connect, database, migrate
import holo_m3_fast_registry as fast
import holo_m3_increment as increment
from holo_m3_observations import add_batch
from holo_m3_register import read, sha, utc_now, write
import holo_m3_rolling as rolling


def fixture(root, scratch):
    runs = root/'runs'
    runs.mkdir()
    scratch.mkdir()
    seed = runs/'holo-m3-nvme-seed'
    seed.mkdir()
    seal={'label':seed.name+'-observations','expected':0,'git_head':'fixture','runtime_hash':'fixture'}
    result={'status':'OBSERVATIONS_STAGED'}
    write(seed/'frozen_catalog.json',seal)
    write(seed/'catalog_receipt.json',result)
    write(seed/'phase_receipt.json',{})
    old = database(root/'batches'/seed.name)
    migrate(old)
    with connect(old) as db:
        add_batch(db,seed,seal,utc_now())
        db.execute("UPDATE run SET error_summary=? WHERE id=?", ('{"status":"OBSERVATIONS_STAGED"}',seal['label']))
        db.execute("INSERT INTO pdb_entry(id) VALUES ('1ABC')")
    controller = runs/'holo-m3-nvme-controller'
    (controller/'partitions').mkdir(parents=True)
    m2 = runs/'holo-m2-nvme-fixture'
    m2.mkdir()
    pin={'pdb_id':'1ABD','revision':'1.2','source_url':'https://localhost/fixture','file_type':'pdbx_mmcif_gzip'}
    write(m2/'frozen.json',{'files':[pin]})
    write(controller/'partitions/b0001.json',[{'source':pin}])
    write(controller/'rolling_plan.json', {'denominator':1,'exclusions':{},'scope':'test-only',
        'partitions':[{'id':'b0001','entries':1,'sha256':sha(controller/'partitions/b0001.json')}]})
    write(root/'acceptance.json',{'accepted':True,'catalog_run':seed.name,'pending_technical':[]})
    return old, controller, runs/(controller.name+'-b0001-phase-001')


def exercise(root, scratch, action):
    runs = root/'runs'
    seed = runs/'holo-m3-nvme-seed'
    controller = runs/'holo-m3-nvme-controller'
    a=SimpleNamespace(root=root,run=controller,seed_run=seed,prior=[],m1=root,index=root,reference_run=root,
        git_head='fixture',acceptance=root/'acceptance.json',batch_size=1,jobs=1,fetch_jobs=4,reserve_gib=0,
        primary_budget=1,archive_ancillary=2,retry_jobs=1,max_retries=1,max_pending=4,max_main_batches=None,
        plan_only=False,registry_scratch=scratch)
    exit_now = lambda: os.kill(os.getpid(),signal.SIGKILL)
    copy = fast.copy_digest
    publish = fast.publish_registry
    once = rolling.once
    disk_usage = shutil.disk_usage

    def copy_at_boundary(source, target):
        if target.name=='.nvme-writeback.tmp':
            if action=='mid-writeback':
                with target.open('xb') as f:
                    with source.open('rb') as src:
                        f.write(src.read(256))
                    f.flush()
                    os.fsync(f.fileno())
                exit_now()
            if action=='hold':
                (root/'held').touch()
                time.sleep(25)
        return copy(source,target)

    def publish_at_boundary(staged,target):
        publish(staged,target)
        if action=='file-before-receipts':
            exit_now()

    def once_at_boundary(path, value):
        once(path,value)
        if action=='receipt-before-head' and path==controller/'receipts/b0001.json':
            exit_now()

    def available(path):
        usage = disk_usage(path)
        path = Path(path)
        if ((action=='scratch-space' and path.is_relative_to(scratch)) or
            (action=='data-space' and path.is_relative_to(root/'batches'))):
            return usage._replace(free=1)
        return usage

    def stage(a, run, label, rows, previous, preflight, **kwargs):
        assert label=='b0001' and previous==seed
        target=runs/f'{run.name}-{label}'
        target.mkdir(exist_ok=True)
        args=SimpleNamespace(root=root,m2_run=runs/'holo-m2-nvme-fixture',m3_run=target,batch=target.name,
            expected_entries=1,seed_run=seed,reference_run=root,index=root,git_head='fixture',adopt_m2=True,
            defer_pending=True,passes=1,jobs=1,registry_scratch=scratch)
        with patch.dict(os.environ,{'APHCP_ROLLING_RESERVE_BYTES':'1'}):
            increment.run_pipeline(args)
        return {'catalog_run':target.name+'-phase-001','total':1,'pending':[],'settled':1,'network_bytes':0}

    def evidence(m2,batch,selected):
        p='1ABD'
        assert set(selected)=={p}
        return {'batch':batch,'entries':[p],'candidates':[],'entry_evidence':{p:{'state':'REVIEW','stratum':'fixture'}},
                'source_run':str(m2),'source_manifest_sha256':sha(m2/'frozen.json')}, []

    def classify(source, reference, out, jobs):
        out.touch(exist_ok=True)
        return {'candidates':0}

    with patch.multiple(fast,copy_digest=copy_at_boundary,publish_registry=publish_at_boundary), \
         patch.object(shutil,'disk_usage',available), \
         patch.multiple(increment,prior_inputs=evidence,annotate_batch=classify), \
         patch.multiple(rolling,stage_batch=stage,once=once_at_boundary,prepare=lambda *a: {'checks':[]}):
        try:
            rolling.rolling(a)
        except BlockingIOError as exc:
            raise SystemExit(17) from exc
        except RegistryDiskReserve as exc:
            raise SystemExit(73) from exc


def assert_old(old, expected):
    with connect(old,readonly=True) as db:
        assert [x[0] for x in db.execute('SELECT id FROM pdb_entry')] == ['1ABC']
    assert sha(old)==expected


def trial_dispatch(root, scratch):
    class Dispatched(Exception):
        pass

    run=root/'holo-m3-nvme-dispatch'
    a=SimpleNamespace(root=root,git_head='fixture',index=root,reference_run=root,jobs=1,owner_fds=(),
        archive=SimpleNamespace(limit=4,ancillary=2,folder=root/'slots'),primary_budget=1,reserve_gib=0,
        registry_scratch=scratch,registry_scratch_batch='b0002')
    sent=[]
    def launch(command, **kwargs):
        sent.append(command)
        raise Dispatched
    for label in ('b0001','b0002','b0002-r01','b0003'):
        with patch.multiple(rolling,preflight_sources=lambda rows, checks: ([],[{'content_length':1}]),
                            disk_guard=lambda *args: None,prepare_m2=lambda *args: 0), patch.object(rolling.subprocess,'Popen',launch):
            try:
                rolling.stage_batch(a,run,label,[],root,{'checks':[]})
            except Dispatched:
                assert ('--registry-scratch' in sent[-1])==(label=='b0002')
            else:
                raise AssertionError('increment process was not dispatched')
    return {'nvme_primary_dispatches':sum('--registry-scratch' in command for command in sent),
            'ordinary_dispatches':sum('--registry-scratch' not in command for command in sent)}


def check(data_root, scratch_root):
    cases=('mid-writeback','file-before-receipts','receipt-before-head','competing-writer','scratch-space','data-space')
    results={}
    for mode in cases:
        root=data_root/mode
        root.mkdir()
        scratch=scratch_root/mode
        old,controller,phase=fixture(root,scratch)
        old_hash=sha(old)
        target=database(root/'batches'/phase.name)
        ledger=controller/'receipts/b0001.json'
        commit=phase/'nvme_commit.json'
        prefix=[sys.executable,'-B',__file__,'--child',str(root),str(scratch)]
        expect=-signal.SIGKILL
        if mode=='competing-writer':
            with subprocess.Popen([*prefix,'hold']) as p:
                deadline=time.monotonic()+12
                while not (root/'held').is_file() and time.monotonic()<deadline and p.poll() is None:
                    time.sleep(.05)
                try:
                    assert (root/'held').is_file()
                    assert subprocess.run([*prefix,'normal'],timeout=10).returncode==17
                    assert_old(old,old_hash)
                finally:
                    if p.poll() is None:
                        p.kill()
                    # Close the old lease before retrying.
                    p.wait(timeout=8)
        else:
            expect={'scratch-space':0,'data-space':73}.get(mode,expect)
            assert subprocess.run([*prefix,mode],timeout=20).returncode==expect
        assert_old(old,old_hash)
        state={'old_source_readable_and_unchanged':True}
        if mode!='scratch-space':
            assert read(controller/'catalog_head.json')['catalog_run']=='holo-m3-nvme-seed'
            if mode=='mid-writeback':
                assert target.with_name('.nvme-writeback.tmp').stat().st_size==256
            if mode in {'mid-writeback','competing-writer','data-space'}:
                assert not target.exists() and not commit.exists()
            if mode=='file-before-receipts':
                assert target.is_file() and commit.is_file() and not (phase/'catalog_receipt.json').exists()
                assert sha(target)==read(commit)['sha256']
                scratch.rename(scratch.with_name('interrupted-scratch'))
                state['recovered_from_persistent_copy_without_nvme']=True
            if mode=='receipt-before-head':
                assert target.is_file() and ledger.is_file() and (phase/'phase_receipt.json').is_file()
            prior_db = sha(target) if target.exists() else None
            assert subprocess.run([*prefix,'normal'],timeout=20).returncode==0
            if prior_db is not None:
                assert sha(target)==prior_db
        else:
            assert target.is_file() and not commit.exists()
            state['ordinary_path_completed']=True
        if mode=='data-space':
            state['full_data_disk_rejected_without_publication']=True
        assert target.is_file() and read(controller/'catalog_head.json')['catalog_run']==phase.name
        expected=sha(ledger),sha(target),sha(phase/'catalog_receipt.json')
        assert subprocess.run([*prefix,'normal'],timeout=20).returncode==0
        assert expected==(sha(ledger),sha(target),sha(phase/'catalog_receipt.json'))
        assert len(list(ledger.parent.glob('*.json')))==1
        with connect(target,readonly=True) as db:
            assert [x[0] for x in db.execute('SELECT id FROM pdb_entry ORDER BY id')]==['1ABC','1ABD']
            assert db.execute("SELECT COUNT(*) FROM run_item WHERE pdb_id='1ABD'").fetchone()[0]==1
        assert not target.with_name('.nvme-writeback.tmp').exists()
        assert read(phase/'catalog_receipt.json')['registry']==str(target)
        state['replay_preserved_receipt_and_database']=True
        results[mode]=state
    results['single_primary_scope']=trial_dispatch(data_root/'data-space',scratch_root/'data-space')
    return results


if __name__=='__main__':
    if sys.argv[1:2]==['--child']:
        exercise(Path(sys.argv[2]),Path(sys.argv[3]),sys.argv[4])
    else:
        p=argparse.ArgumentParser(description=__doc__)
        p.add_argument('--data-dir',type=Path,required=True)
        p.add_argument('--scratch-dir',type=Path,required=True)
        p.add_argument('--output',type=Path,required=True)
        a=p.parse_args()
        assert a.data_dir.resolve().stat().st_dev!=a.scratch_dir.resolve().stat().st_dev
        with TemporaryDirectory(prefix='m3-fast-faults-',dir=a.data_dir.resolve()) as data, \
             TemporaryDirectory(prefix='m3-fast-faults-',dir=a.scratch_dir.resolve()) as scratch:
            result=check(Path(data),Path(scratch))
        write(a.output,result)
        print(result,flush=True)
