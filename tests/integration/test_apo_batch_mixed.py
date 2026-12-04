import json
import sqlite3

import pytest

from apo_batch_mixed import partition, route
from apo_batch_release import freeze


def test_id_only_freeze_routes_from_exact_catalog(tmp_path, monkeypatch):
    path = tmp_path/'catalog'
    db = sqlite3.connect(path)
    db.execute('CREATE TABLE run_item(object_id, pdb_id, status, output_uri, error_message, stage, updated_at, run_id)')
    source = tmp_path/'systems'
    names = ['holo:1ABC:a','holo:1ABC:b']
    for i,sid in enumerate(names):
        identity = dict(pdb_id='1ABC',revision='1.0',source_sha256='abc',model_scope=[1],binding_instances=[1]*(i+1),target_residue_instances=[1])
        evidence = dict(identity=identity,role='REVIEW',type=dict(primary_class='SMALL_MOLECULE'),
                        qc=dict.fromkeys(('coordinate_identity','experimental_fidelity','topology','partner_scope_qc'),'PASS'),
                        files={'source_mmcif':dict(path='original',sha256='abc')})
        db.execute('INSERT INTO run_item VALUES(?,?,?,?,?,?,?,?)',(sid,'1ABC','REVIEW','site'+str(i),json.dumps(evidence),'STRUCTURE_OBSERVATION',1,'a'))
    db.commit()
    source.write_text('\n'.join(names))
    target = tmp_path/'freeze'
    freeze(source,path,target)
    first, second = json.loads((target/'part_000001.json').read_text())
    import gemmi
    from types import SimpleNamespace
    block=gemmi.cif.read_string("data_x\n_exptl.method 'X-RAY DIFFRACTION'\n").sole_block()
    monkeypatch.setattr('apo_c_complex_pilot.open_original',lambda *args:(block,[SimpleNamespace(num=1)],None))
    assert route(first,db,{},{}) == ('ordinary',[],'REVIEW')
    assert route(second,db,{},{}) == ('complex',[],'REVIEW')
    from apo_c_natural_roster import metadata_status
    original=json.loads(db.execute('SELECT error_message FROM run_item WHERE object_id=?',(names[0],)).fetchone()[0])
    assert metadata_status(original,'REVIEW',first['system_uri'])=='ordinary_metadata_eligible'
    original['qc']['topology']='REVIEW'
    assert metadata_status(original,'REVIEW',first['system_uri'])=='holo_qc_not_pass'
    with pytest.raises(ValueError,match='unbound Holo evidence'):
        route(second,db,{names[1]:dict(system_id=names[0],identity=first['identity'])},{})
    with pytest.raises(ValueError,match='differs from frozen catalog'):
        route(dict(first,source_uri='other'),db,{},{})
    db.close()


@pytest.mark.parametrize('counts', [(100,0),(0,7),(1,99),(3,4),(0,0)])
def test_cold_budget_is_shared(counts):
    allocations = partition(128,dict(zip(('ordinary','complex'),counts)))
    assert sum(allocations.values())==(128 if any(counts) else 0)
    assert all(v==0 for k,v in zip(counts,allocations.values()) if not k)
