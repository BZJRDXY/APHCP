
import pytest
import requests

from apo_c_discovery_routes import (
    EXACT_SEQUENCE_SITE_MODE, PAIR_MODE, annotate_entity_routes, entity_route_basis, rank_ordinary_candidates,
    ordinary_route, routed_entity_proof,
)
from apo_c_ordinary_dispatch import discover_ordinary_route
from apo_c_pilot import RcsbPageError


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


def test_empty_accession_route_with_exact_sequence_candidates_is_not_zero(monkeypatch):
    primary = dict(system_id="holo:1AAA:test", holo="1AAA", identity_mode=PAIR_MODE, entities={})
    secondary = primary | {"identity_mode": EXACT_SEQUENCE_SITE_MODE, "entities": {"2AAA": ["2AAA_1"]}}
    monkeypatch.setattr("apo_c_discovery_routes.freeze_route",
        lambda *args, **kwargs: (primary, {"status": "ZERO_CANDIDATES", "identity_mode": PAIR_MODE}))
    monkeypatch.setattr("apo_c_discovery_routes.freeze_exact_site_sequence",
        lambda *_: (secondary, {"status": "HAS_CANDIDATES"}))
    route, note = ordinary_route(None, {}, None, sequence_if_at_most=8, verify_deposited_pair=True,
                                 recover_deposited_site=True, recover_exact_sequence=True)
    assert list(route["entities"]) == ["2AAA"]
    assert note["status"] == "HAS_CANDIDATES"
    assert note["prior_discovery_status"] == "ZERO_CANDIDATES"


@pytest.mark.parametrize("issue,retries,status", [
    (requests.Timeout("test timeout"), 2, "HAS_CANDIDATES"),
    (ValueError("invalid pagination"), 1, "TECHNICAL_QUERY_FAILURE"),
])
def test_ordinary_discovery_only_retries_transient_transport(monkeypatch, issue, retries, status):
    calls = []
    def route(*args, **kwargs):
        calls.append(1)
        if len(calls) == 1:
            raise RcsbPageError("test", 0, None, [], [], issue) from issue
        return {"entities": {"2AAA": ["2AAA_1"]}}, {"status": "HAS_CANDIDATES"}

    monkeypatch.setattr("apo_c_ordinary_dispatch.ordinary_route", route)
    _, note = discover_ordinary_route(None, {}, None, stop=lambda: False)
    assert len(calls) == retries
    assert note["status"] == status and len(note["query_attempt_failures"]) == 1


@pytest.mark.parametrize("candidates, outcome", [
    ({"2AAA": ["2AAA_1"]}, "HAS_CANDIDATES"),
    ({}, "ZERO_CANDIDATES"),
    (None, "EXACT_SEQUENCE_TARGET_IDENTITY_UNRESOLVED"),
])
def test_absent_deposited_accession_uses_exact_sequence_and_retains_its_outcome(monkeypatch, candidates, outcome):
    case = {"id": "holo:1AAA:site", "pdb": "1AAA"}
    discovered = None if candidates is None else dict(
        system_id=case["id"], holo=case["pdb"], entities=candidates, identity_mode=EXACT_SEQUENCE_SITE_MODE)
    monkeypatch.setattr("apo_c_discovery_routes.freeze_route",
                        lambda *args, **kwargs: (None, {"status": "NO_DEPOSITED_UNIPROT"}))
    monkeypatch.setattr("apo_c_discovery_routes.freeze_exact_site_sequence",
                        lambda *_: (discovered, {"status": outcome}))
    route, note = ordinary_route(None, case, None, sequence_if_at_most=8, verify_deposited_pair=True,
                                recover_deposited_site=True, recover_exact_sequence=True)
    assert note["prior_discovery_status"] == "NO_DEPOSITED_UNIPROT"
    assert note["status"] == note["exact_sequence_status"] == outcome
    if candidates:
        assert entity_route_basis(route, "2AAA", "1") == ["exact_deposited_sequence"]
    else:
        assert route is None
