
from functools import lru_cache
from types import SimpleNamespace

import pytest

import apo_mixed_review as mixed
from apo_c_pilot import read_json, sha
from holo_archive_runtime import durable_json


def test_legacy_batch_enrollment_code_is_not_executed():
    source = b"""
raise RuntimeError("historical answers must not be loaded")
def measure():
    return 42
"""
    ns = mixed.load_definitions({"scorer": source}, "scorer", {"measure"}, {})
    assert ns["measure"]() == 42
    with pytest.raises(ValueError, match="function is missing"):
        mixed.load_definitions({"scorer": source}, "scorer", {"unknown"}, {})


def test_complete_scope_checks_extra_crystal_polymer_and_ignores_the_target_copy():
    observed = SimpleNamespace(label_seq=7, entity_id="receptor")
    units = {"1.A": ("receptor-op", [("A", observed)]), "1.L": ("target-op", [])}
    subject = {"source_uri": "fixed", "identity": {"source_sha256": "x", "revision": "1.1",
               "pdb_id": "1ABC", "model_scope": [1], "assembly": "1", "binding_instances": [["1.A", "A", "1"]]}}
    neighbor = {"key": ["B", "B", "9", "ALA", "2_555", "Polymer"], "closest": 3.57}
    def survey(key, model, coordinates, ignored):
        assert ignored == [("A", "receptor-op"), ("L", "target-op")]
        return [neighbor, {"key": ["C", "C", "1", "SO4", "1_555", "NonPolymer"]}]
    science = {
        "original": lambda *_: (None, [SimpleNamespace(num=1)], {"X-RAY DIFFRACTION"}, {"receptor"}),
        "units": lambda *_: units,
        "targets_from": lambda *_: ([(None, [0., 0., 0.])], [("1.L",)], {}, {}),
        "res_coords": lambda *_: [(None, [1., 0., 0.])],
        "topo": lambda *_: ([], [], []),
        "crystal": lambda *_: object(),
        "gather_extra_crystal": survey,
    }
    context, _, issues = mixed.holo_context(subject, science)
    assert issues == ["additional_holo_crystal_scope_unresolved"]
    assert context["holo_crystal_neighbors"] == [neighbor]


def test_changed_scorer_dependency_is_rejected(tmp_path):
    path = tmp_path / "scorer.py"
    path.write_bytes(b"original")
    expected = sha(path)
    assert mixed.bound_source(path, expected) == b"original"
    path.write_bytes(b"changed")
    with pytest.raises(ValueError, match="fingerprint differs: scorer.py"):
        mixed.bound_source(path, expected)


@pytest.mark.parametrize("observed,issues,expected", [
    ("supported", [], "credible_structural_empty_site"),
    ("supported", ["independent_interface_scope_unresolved"], "hold_independent_review"),
    ("confirmed_occupied", [], "wrong_competitive_occupancy"),
    ("hold_independent_review", [], "hold_independent_review"),
    ("wrong_unknown_scorer_state", [], "unresolved_independent_measurement"),
])
def test_review_disposition_is_conservative(observed, issues, expected):
    record = dict(scope=mixed.SCOPE, complete_target_scope={"complete": True}, candidate="1ABC",
                  apo_observation={"required_chain_assignment": [["1.A", "1.B"]], "instance": "1.B"},
                  apo_original={"path": "a", "sha256": "x", "revision": "1.0"})
    science = {"original": lambda *_: (None, [object()], {"X-RAY DIFFRACTION"}),
               "eval_receipt": lambda *_: {"status": observed, "flags": ["retained_scorer_detail"]}}
    context = ({"proof": {"holo_required_copies": ["1.A"]}}, None, issues)
    result = mixed.assess_copy(record, {}, science, context)
    assert result["status"] == expected and "retained_scorer_detail" in result["flags"]
    if issues:
        assert all(issue in result["flags"] for issue in issues)
    record["scope"] = "local_observed_footprint"
    assert mixed.assess_copy(record, {}, science, context)["status"] == "hold_independent_review"


def test_receipt_uses_sealed_exact_copies_and_retains_measurement_failures(tmp_path, monkeypatch):
    sid, pdb = "holo:1ABC:site", "2ABC"
    holo, apo = tmp_path / "holo.mmcif", tmp_path / "apo.mmcif"
    holo.write_bytes(b"holo")
    apo.write_bytes(b"apo")
    sample = {"id": sid, "identity": {"source_sha256": sha(holo)}, "source_uri": str(holo)}
    site = tmp_path / "by_site/holo_1ABC_site"
    screen = site / "screen/2ABC/screen.json"
    screen.parent.mkdir(parents=True)
    screen.write_text("{}")
    path = site / "deliveries/2ABC.verified.json"
    path.parent.mkdir()
    records = [
        dict(system_id=sid, candidate=pdb, holo_identity=sample["identity"], holo_original=str(holo),
             apo_original={"path": str(apo), "sha256": sha(apo)}, apo_observation={"instance": inst})
        for inst in ("1.A", "1.B")
    ]
    durable_json(path, dict(records=records, system_id=sid, pdb=pdb, screen_sha256=sha(screen),
                            file_sha256={str(holo): sha(holo), str(apo): sha(apo)}))
    durable_json(tmp_path / "samples.json", [sample])
    durable_json(tmp_path / "dispatch_registration.json",
                 dict(inputs={"samples.json": sha(tmp_path / "samples.json")}))
    index = tmp_path / "dispatch_consumer_index.json"
    close = tmp_path / "dispatch_closeout.json"
    durable_json(index, dict(sites=[dict(system_id=sid, qualified_copies=2, qualified_pairs=1)]))
    durable_json(close, dict(files={index.name: sha(index)}, screen={"state": "screened"}))
    monkeypatch.setattr(mixed, "current_decisions", lambda *a, **k: SimpleNamespace(receipt=lambda raw: raw))
    monkeypatch.setattr(mixed, "load_scorer", lambda *_: {
        name: lru_cache()(lambda: None) for name in ("original", "units", "crystal", "asset_index", "checked")
    })
    monkeypatch.setattr(mixed, "holo_context", lambda *_: object())

    def assay(record, *_):
        if record["apo_observation"]["instance"] == "1.B":
            raise ValueError("altloc unavailable")
        return {"status": "credible_structural_empty_site"}

    monkeypatch.setattr(mixed, "assess_copy", assay)
    output = tmp_path / "review.json"
    mixed.review_complex(tmp_path, tmp_path / "scorer.py", "scorer_sha", output)
    receipt = read_json(output)
    assert receipt["schema"] == 1 and receipt["dispatch_sha256"] == sha(close)
    assert receipt["scorer_sha256"] == "scorer_sha"
    assert [(row["pair_sha256"], row["verdict"]["status"]) for row in receipt["records"]] == [
        (sha(path), "credible_structural_empty_site"), (sha(path), "unresolved_independent_measurement")
    ]
    assert receipt["records"][1]["verdict"]["reason"] == "ValueError: altloc unavailable"
    assert mixed.review_complex(tmp_path, tmp_path / "scorer.py", "scorer_sha", output)["review_sha256"] == sha(output)

    durable_json(index, dict(sites=[dict(system_id=sid, qualified_copies=3, qualified_pairs=1)]))
    durable_json(close, dict(files={index.name: sha(index)}, screen={"state": "screened"}))
    with pytest.raises(ValueError, match="copy inventory"):
        mixed.review_complex(tmp_path, tmp_path / "scorer.py", "scorer_sha", tmp_path / "missing.json")
    assert not (tmp_path / "missing.json").exists()
