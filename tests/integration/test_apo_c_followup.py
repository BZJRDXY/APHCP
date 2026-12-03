import json

import gemmi
import pytest

from apo_c_complete_site import crystal_environment
from apo_c_pilot import sha
from apo_c_site_fetch import publish_pair
from apo_c_use_decisions import UsePolicyError, apo_key, holo_key, live_index, verified_view


def test_noncrystalline_environment_requires_the_registered_method():
    structure=gemmi.Structure()
    assert crystal_environment(structure,"X-RAY DIFFRACTION")=="XRAY_UNIT_CELL_MISSING_OR_INVALID"
    assert crystal_environment(structure,"ELECTRON MICROSCOPY")=="NOT_APPLICABLE_NONCRYSTALLOGRAPHIC"
    structure.cell=gemmi.UnitCell(50,60,70,90,90,90)
    assert crystal_environment(structure,"X-RAY DIFFRACTION")=="XRAY_SPACE_GROUP_MISSING_OR_INVALID"
    structure.spacegroup_hm="P 1"
    assert crystal_environment(structure,"X-RAY DIFFRACTION") is None


def test_late_publication_checks_current_policy_and_preserves_sibling(tmp_path):
    def put(path,value):
        path.parent.mkdir(parents=True,exist_ok=True)
        path.write_text(json.dumps(value),encoding="utf-8")
    def bind(root,version,decisions):
        f=root/"use_decisions.json"
        put(f,{"schema_version":1,"version":version,"decisions":decisions})
        binding={"version":version,"sha256":sha(f)}
        put(root/"run.json",{"use_decisions":binding})
        return binding

    root=tmp_path/"research"
    bind(root,"historic",[])
    sid,pdb="holo:9AAA:trial","9AAB"
    outcomes=root/"discovery_outcomes.json"
    put(outcomes,{sid:{}})
    site=root/"by_site"/"holo_9AAA_trial"
    screen=site/"screen"/pdb/"screen.json"
    put(screen,{"status":"PASS"})
    identity={"source_sha256":"a"*64,"revision":"1.0","assembly":"1","model_scope":[1],"target_residue_instances":[]}
    original={"sha256":"b"*64,"revision":"1.0"}
    one,two=({"assembly":"1","model":1,"instance":f"1.{x}"} for x in "AB")
    records=[dict(system_id=sid,candidate=pdb,holo_identity=identity,apo_original=original,apo_observation=o)
             for o in (one,two)]
    receipt=dict(system_id=sid,pdb=pdb,screen_sha256=sha(screen),verified_utc="2026-01-01T00:00:00+00:00",
                 records=records,audits=[{"target_projection":"MEASURED_NO_OVERLAP"}]*2)
    rule=dict(system_id=sid,holo=holo_key(identity),apo=apo_key(pdb,original,one),status="HOLD_INDEPENDENT_REVIEW",
              use="EMPTY_SITE_APO",reason="REVIEW",evidence={"method":"test"},
              effective_utc="2026-01-01T00:00:00+00:00")
    view=root/"current_consumption_v1"

    def late(run,submitted_sid,submitted_pdb):
        assert (run,submitted_sid,submitted_pdb)==(root,sid,pdb)
        binding=bind(view,"current",[rule])
        (view/"by_site").symlink_to(site.parent,target_is_directory=True)
        (view/"discovery_outcomes.json").symlink_to(outcomes)
        put(root/"current_consumption.json",{"policy":binding,"current_consumption_root":str(view)})
        put(site/"deliveries"/(pdb+".verified.json"),receipt)
        return receipt

    published=publish_pair(root,sid,pdb,late)
    assert [r["apo_observation"] for r in published["records"]]==[two]
    assert len(verified_view(root,sid,pdb)["records"])==1
    assert live_index(root)["sites"][0]["first"]["eligible_instances"]==[two]
    (root/"current_consumption.json").unlink()
    with pytest.raises(UsePolicyError,match="CURRENT_CONSUMPTION_MISSING"):
        verified_view(root,sid,pdb)
