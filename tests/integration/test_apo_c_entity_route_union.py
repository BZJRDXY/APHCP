
import pytest

from apo_c_discovery_routes import (
    EXACT_SEQUENCE_SITE_MODE, PAIR_MODE, annotate_entity_routes, entity_route_basis, rank_ordinary_candidates,
    routed_entity_proof,
)


def test_union_preserves_both_query_bases_under_one_pdb(monkeypatch):
    primary = dict(system_id="holo:1AAA:test", holo="1AAA", identity_mode=PAIR_MODE,
                   entities={"2AAA":["2AAA_1","2AAA_3"], "3AAA":["3AAA_1"]}, mapping={"mappings":[]})
    supplementary = dict(system_id="holo:1AAA:test", holo="1AAA", identity_mode=EXACT_SEQUENCE_SITE_MODE,
                        entities={"2AAA":["2AAA_2","2AAA_3"], "4AAA":["4AAA_1"]})
    union = annotate_entity_routes(primary,supplementary)
    assert union["entities"] == {"2AAA":["2AAA_1","2AAA_2","2AAA_3"], "3AAA":["3AAA_1"], "4AAA":["4AAA_1"]}
    assert entity_route_basis(union,"2AAA","1") == ["same_deposited_construct"]
    assert entity_route_basis(union,"2AAA","2") == ["exact_deposited_sequence"]
    assert entity_route_basis(union,"2AAA","3") == ["same_deposited_construct","exact_deposited_sequence"]
    monkeypatch.setattr("apo_c_discovery_routes.deposited_site",lambda *a:{"proof":1})
    monkeypatch.setattr("apo_c_discovery_routes.deposited_copy_proof",lambda *a, **k:None)
    monkeypatch.setattr("apo_c_discovery_routes.exact_deposited_pair",lambda *a, **k:{"basis":"tested_exact"})
    b=dict(exact_sequence_site_discovery={"test":"scope"})
    for entity,expected in (("1",None),("2","exact_deposited_sequence"),("3","exact_deposited_sequence")):
        _, chosen=routed_entity_proof(None,union,b,None,None,"2AAA",{"entity_id":entity},{})
        assert chosen["proof_route"] == expected
    union["entity_route_basis"]["2AAA_1"].append("exact_deposited_sequence")
    with pytest.raises(ValueError,match="frozen responses"):
        entity_route_basis(union,"2AAA","1")
    union["entity_route_basis"]["2AAA_2"] = ["accession"]
    with pytest.raises(ValueError,match="frozen responses"):
        entity_route_basis(union,"2AAA","2")


def test_optional_rank_covers_full_list_and_preserves_default_order():
    entities={"3AAA", "2AAA", "4AAA"}
    assert rank_ordinary_candidates(entities) == ["2AAA","3AAA","4AAA"]
    out=rank_ordinary_candidates(entities,{"2AAA":(0,), "3AAA":(1,), "4AAA":(1,)})
    assert out == ["3AAA","4AAA","2AAA"]
    with pytest.raises(ValueError,match="complete"):
        rank_ordinary_candidates(entities,{"2AAA":(1,)})
