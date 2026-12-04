import hashlib
import json
import sqlite3

import pytest

from apo_batch_mixed import route
from apo_c_natural_roster import QC, frame
from apo_c_observed_admission import ROLE_ONLY, load_reviews, observed_blockers


def sample():
    ident=dict(pdb_id='1ABC', revision='1.0', assembly='1', model_scope=[1], source_sha256='a'*64,
               binding_instances=[['1.A','A','1']],target_residue_instances=[['1.B','B','1']])
    blob=json.dumps(ident,sort_keys=True,separators=(',',':')).encode()
    sid='holo:1ABC:'+hashlib.sha256(blob).hexdigest()[:28]
    record=dict(system_id=sid,identity=ident,role='REVIEW',qc=dict.fromkeys(QC,'PASS'),type=dict(primary_class='SMALL_MOLECULE'),
                files=dict(source_mmcif=dict(path='original',sha256='a'*64),system_cif=dict(path='system',sha256='b'*64)))
    member=dict(system_id=sid,pdb_id='1ABC',revision='1.0',assembly='1',source_model=1,source_sha256='a'*64,
                system_sha256='b'*64,primary_class='SMALL_MOLECULE')
    return record,{sid:(member, dict(status='REVIEW',reasons=[ROLE_ONLY]))}


def test_observed_needs_exact_review():
    record,reviews=sample()
    sid=record['system_id']; member,result=reviews[sid]
    assert observed_blockers(record,{})==['observed_structure_review_unavailable']
    assert observed_blockers(record,reviews)==[]
    assert observed_blockers(record,{sid:(dict(member,source_sha256='other'),result)})==['observed_review_identity_mismatch']
    assert 'prior_qc_pending' in observed_blockers(record,{sid:(member,dict(result,reasons=[ROLE_ONLY,'prior_qc_pending']))})
    record['identity']['binding_instances'][0][0]='2.A'
    assert observed_blockers(record,reviews)==['observed_review_identity_mismatch']


def test_observed_roster_and_dispatch(tmp_path):
    rec,reviews=sample();sid=rec['system_id'];catalog=tmp_path/'catalog'
    case=dict(id=sid,pdb='1ABC',identity=rec['identity'],qc=rec['qc'],system_uri='system',source_uri='original')
    with sqlite3.connect(catalog) as db:
        db.execute('CREATE TABLE run_item(object_id,object_type,pdb_id,status,output_uri,error_message,stage,updated_at,run_id)')
        for i in range(2):
            db.execute('INSERT INTO run_item VALUES(?,?,?,?,?,?,?,?,?)',(sid,'observation','1ABC','OBSERVED','system',json.dumps(rec),'STRUCTURE_OBSERVATION',i,i))
        db.commit()
        assert route(case,db,{},{},reviews)==('ordinary',[],'REVIEW')
        assert route(case,db,{},{})[0]=='deferred'
        assert route(dict(case,source_uri='another'),db,{},{},reviews)[1]==['observed_review_identity_mismatch']
        assert len(frame(catalog,set(),tmp_path,reviews)[0])==1
        keep=tmp_path/'past';keep.mkdir()
        assert frame(catalog,{'1ABC'},keep,reviews)[1]['historical_holo_pdb']==1


def test_unpinned_review_rejected(tmp_path,monkeypatch):
    path=tmp_path/'receipt.json'; path.write_text('{}')
    monkeypatch.setenv('APO_OBSERVED_RECEIPT',str(path));monkeypatch.setenv('APO_OBSERVED_RECEIPT_SHA256','a'*64)
    with pytest.raises(ValueError,match='fingerprint differs'):
        load_reviews()
