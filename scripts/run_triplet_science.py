"""Frozen native observation -> separate descriptive sidecar. Never update the source."""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from contextlib import closing
import hashlib
import json
import multiprocessing
from pathlib import Path
import sqlite3
import sys
import time
import zlib

import gemmi
import numpy as np
import scipy

from triplet_native_read import get, open_snapshot
from triplet_science import annotate, FORMAT, SCOPE
from triplet_sources import checked, digest, dump, readonly, require

SCHEMA = '''
create table metadata(key text primary key, value text not null);
create table annotation(trial integer primary key, sid text not null, pid integer not null,
 qualified_no integer not null, flags integer not null, motion text not null,
 raw_sha text not null, payload blob not null, unique(sid,pid,qualified_no));
'''
FIELDS = 'trial,sid,pid,qualified_no,flags,motion'


def canonical(obj):
    return json.dumps(obj,sort_keys=True,allow_nan=False,separators=(',',':')).encode()


def code_pins(context, volumes=False):
    scripts = ['run_triplet_science','triplet_science','triplet_native_read','triplet_sources',
               'triplet_motion_math','verify_triplet_native','triplet_project','triplet_manifest']
    if volumes:
        scripts.append('triplet_volumes')
    if context:
        scripts += ['triplet_science_context','triplet_native','triplet_motion_atoms',
                    'triplet_motion_space','triplet_symmetry']
    return {f:digest(Path(__file__).with_name(f+'.py'))[0] for f in scripts}


def counts(a):
    c=Counter(rows=1)
    c[a['motion']]+=1
    c['members']+=a['target']['n']
    c['multi_member']+=int(a['target']['n']>1)
    c['links']+=len(a['target']['links'])
    c['unreached']+=len(a['target']['unreached'])
    c['sequence_difference']+=int(any(not z['identical_sequence'] for z in a['construct']))
    if a['motion']=='limited':
        require('restriction' in a and not set(a).intersection({'registration','ca','pocket','chain_pairs','context'}),
                'Leaked restricted measurement')
        return c
    require(a['motion']=='measured' and 'restriction' not in a,'Unknown status')
    reg=a['registration']
    c['blocks_'+reg['blocks']['status']]+=1
    c.update('registration_'+v for v in reg['issues'])
    c['common_ca']+=len(a['ca']['axis'])
    c['expected_ca']+=a['ca']['expected']
    c['site_positions']+=len(a['pocket'])
    c['strict_positions']+=sum(bool(v['strict']) for v in a['pocket'].values())
    c['strict_rows']+=int(c['strict_positions']>0)
    for v in a['pocket'].values():
        c.update('site_'+k for k in v['flags'])
        c['site_options']+=len(v['options'])
        c['site_side_rms']+=int(any(o['side_core_A'] is not None for o in v['options']))
    c['multichain']+=int(bool(a['chain_pairs']))
    c['chain_pairs']+=len(a['chain_pairs'])
    for v in a['chain_pairs']:
        c['relative_'+v['relative_status']]+=1
        c.update({'interface_'+k:n for k,n in v['interface'].get('counts',{}).items()})
    if 'context' in a:
        c.update(a['context']['counts'])
    return c


def init(database,context,seal=None,seal_pin=None):
    global SOURCE, CACHE
    if seal is None:
        SOURCE=readonly(database)
    else:
        from triplet_volumes import Reader
        SOURCE=Reader(database,seal,seal_pin)
    CACHE=None
    if context:
        from triplet_native import BatchCache
        CACHE=BatchCache()


def worker(row):
    start=time.process_time()
    record,_=(get(SOURCE,*row[1:4]) if isinstance(SOURCE,sqlite3.Connection)
              else SOURCE.get(*row[1:4]))
    require(tuple(record[k] for k in FIELDS.split(','))==row,'Observation changed')
    a=annotate(record)
    a.update(key=list(row[:4]),assets=record['assets'],record_no=record['evidence']['source']['record_no'],scope=SCOPE)
    if CACHE is not None and record['motion']=='measured':
        from triplet_science_context import enrich
        a['context']=enrich(record,a,CACHE)
    data=canonical(a)
    return row+(hashlib.sha256(data).hexdigest(),zlib.compress(data,3)),counts(a),time.process_time()-start


def read_annotation(db,sid,pid,qualified_no):
    v=db.execute('select '+FIELDS+',raw_sha,payload from annotation where sid=? and pid=? and qualified_no=?',
                 (sid,pid,qualified_no)).fetchone()
    require(v is not None,'No exact annotation')
    raw=zlib.decompress(v[-1])
    require(hashlib.sha256(raw).hexdigest()==v[-2],'Corrupt annotation')
    a=json.loads(raw)
    require(a['format']==FORMAT and a['scope']==SCOPE and a['key']==list(v[:4]) and
            a['direction']=='Holo_to_Apo' and (a['flags'],a['motion'])==v[4:6] and
            bool(a['flags']&255)==(a['motion']=='limited'),'Wrong annotation identity')
    return a


def open_sidecar(folder,summary_pin,native_sha):
    """Use a trusted summary digest and the native snapshot's verified digest."""
    folder=Path(folder)
    checked(folder/'summary.json',summary_pin)
    summary=json.loads((folder/'summary.json').read_bytes())
    checked(folder/'science.sqlite',summary['sha256'])
    db=readonly(folder/'science.sqlite')
    try:
        cfg=json.loads(db.execute("select value from metadata where key='config'").fetchone()[0])
        require(cfg==summary['config'] and cfg['format']==FORMAT and cfg['native_sha']==native_sha,'Wrong snapshot')
        return db
    except Exception:
        db.close()
        raise


def run(database,seal,seal_pin,out,jobs,context=False):
    start=time.monotonic()
    parent=time.process_time()
    require(1<=jobs<=32,'Worker limit')
    volumes=database.is_dir()
    if volumes:
        from triplet_volumes import Reader, object_path
        with closing(Reader(database,seal,seal_pin)) as source:
            pin=source.meta['index']
            rows=source.catalog.execute("""select trial,sid,pid,q,flags,
                case when flags&255 then 'limited' else 'measured' end
                from selected order by trial""").fetchall()
            require(len(rows)==source.meta['records'],'Wrong observation count')
        primary=object_path(database,pin)
    else:
        with closing(open_snapshot(database,seal,seal_pin)) as db:
            rows=db.execute('select '+FIELDS+' from sample order by trial').fetchall()
        pin=json.loads(seal.read_bytes())['sha256']
        primary=database
    require(rows,'Empty source')
    cfg=dict(format=FORMAT,native_sha=pin,seal_sha=seal_pin,context=context,scope=SCOPE,
             code=code_pins(context,volumes),n=len(rows),python=sys.version.split()[0],gemmi=gemmi.__version__,
             numpy=np.__version__,scipy=scipy.__version__)
    out.mkdir(mode=0o700,exist_ok=False)
    fn=out/'science.sqlite'
    totals=Counter()
    cpu=0.
    with closing(sqlite3.connect(fn)) as dst:
        dst.executescript(SCHEMA)
        dst.execute('insert into metadata values (?,?)',('config',canonical(cfg).decode()))
        with ProcessPoolExecutor(jobs,mp_context=multiprocessing.get_context('spawn'),
                                 initializer=init,initargs=(database,context,seal if volumes else None,seal_pin)) as pool:
            for record,c,seconds in pool.map(worker,rows,chunksize=3):
                dst.execute('insert into annotation values (?,?,?,?,?,?,?,?)',record)
                totals.update(c)
                cpu+=seconds
                if totals['rows']%200==0:
                    print('written',totals['rows'],round(time.monotonic()-start,2),flush=True)
        dst.commit()
    readback=Counter()
    with closing(readonly(fn)) as dst:
        require(dst.execute('pragma integrity_check').fetchall()==[('ok',)],'Sidecar integrity')
        require(rows==dst.execute('select '+FIELDS+' from annotation order by trial').fetchall(),'Missing keys')
        for row in rows:
            readback.update(counts(read_annotation(dst,*row[1:4])))
    require(readback==totals and code_pins(context,volumes)==cfg['code'],'Readback or code changed')
    checked(seal,seal_pin)
    checked(primary,pin)
    sha,size=digest(fn)
    summary=dict(config=cfg,sha256=sha,bytes=size,counts=totals,command=sys.argv,jobs=jobs,
                 wall_s=time.monotonic()-start,task_cpu_s=cpu,parent_cpu_s=time.process_time()-parent,
                 readback=len(rows))
    dump(out/'summary.json',summary)
    print(summary,digest(out/'summary.json'))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('database',type=Path)
    p.add_argument('seal',type=Path)
    p.add_argument('seal_pin')
    p.add_argument('out',type=Path)
    p.add_argument('--jobs',type=int,default=8)
    p.add_argument('--context',action='store_true')
    run(**vars(p.parse_args()))
