import hashlib
import sys
from pathlib import Path

import gemmi
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
import apo_c_discovery_routes as discovery


def original(*, accession="P12345", taxon="123", span=(1, 6), alias="A", duplicate=False):
    block = gemmi.cif.Document().add_new_block("example")
    block.set_pair("_exptl.method", "'X-RAY DIFFRACTION'")
    block.set_mmcif_category("_struct_asym.", {"id": ["X", "Y"], "entity_id": ["1", "2"]})
    block.set_mmcif_category("_pdbx_poly_seq_scheme.", {
        "asym_id": ["X", "Y"], "entity_id": ["1", "2"], "pdb_strand_id": [alias, "B"],
    })
    block.set_mmcif_category("_entity_poly_seq.", {
        "entity_id": ["1"] * 6, "num": list(map(str, range(1, 7))),
        "mon_id": ["ALA", "GLY", "SER", "THR", "VAL", "LEU"],
    })
    block.set_mmcif_category("_entity_src_nat.", {"entity_id": ["1"], "pdbx_ncbi_taxonomy_id": [taxon]})
    block.set_mmcif_category("_struct_ref.", {
        "id": ["1", "2"], "entity_id": ["1", "1" if duplicate else "2"],
        "db_name": ["UNP", "UNP"], "pdbx_db_accession": [accession, "P00002"],
    })
    block.set_mmcif_category("_struct_ref_seq.", {
        "ref_id": ["1"], "pdbx_db_accession": [accession], "pdbx_strand_id": [alias],
        "seq_align_beg": ["1"], "seq_align_end": ["6"],
        "db_align_beg": [str(span[0])], "db_align_end": [str(span[1])],
    })
    return block


def test_original_proof_uses_the_deposited_chain_span_and_scope():
    block = original()
    site = discovery.fixed_deposited_chain_site(block, "X", "1", "A", {2, 4})
    assert site["site_positions"] == [[2, 2], [4, 4]]
    assert discovery.fixed_deposited_chain_site(block, "X", "1", "B", {2, 4}) is None
    assert discovery.fixed_deposited_chain_site(block, "X", "1", "A", {2, 7}) is None
    assert discovery.fixed_deposited_chain_site(original(duplicate=True), "X", "1", "A", {2, 4}) is None
    assert discovery.fixed_deposited_chain_site(original(span=(1, 5)), "X", "1", "A", {2, 4}) is None
    observation = {"author_chain": "A", "label_asym": "X", "mapped_site": [
        {"holo_label_seq": n, "candidate_label_seq": n} for n in (2, 4)
    ]}
    alternate = original(accession="Q12345")
    assert discovery.exact_deposited_pair(site, alternate, "1", observation, allow_other_accession=False) is None
    assert discovery.exact_deposited_pair(site, alternate, "1", observation,
                                         allow_other_accession=True)["candidate"]["accession"] == "Q12345"
    wrong_species = original(accession="Q12345", taxon="456")
    assert discovery.exact_deposited_pair(site, wrong_species, "1", observation, allow_other_accession=True) is None
    conflicting_numbering = original(span=(11, 16))
    assert discovery.exact_deposited_pair(site, conflicting_numbering, "1", observation,
                                         allow_other_accession=True) is None



def test_different_deposited_taxa_require_verified_shared_species(tmp_path, monkeypatch):
    left = original()
    site = discovery.fixed_deposited_chain_site(left, "X", "1", "A", {2, 4})
    right = original(accession="Q12345", taxon="456")
    observation = {"author_chain": "A", "label_asym": "X", "mapped_site": [
        {"holo_label_seq": n, "candidate_label_seq": n} for n in (2, 4)
    ]}
    monkeypatch.setattr(discovery, "taxonomy_species",
                        lambda root, taxon: ("123" if taxon == "123" else "789", {"query": taxon}))
    assert discovery.exact_deposited_pair(site, right, "1", observation,
                                         allow_other_accession=True, run=tmp_path) is None
    monkeypatch.setattr(discovery, "taxonomy_species", lambda root, taxon: ("123", {"query": taxon}))
    proof = discovery.exact_deposited_pair(site, right, "1", observation, allow_other_accession=True, run=tmp_path)
    assert proof["shared_species"] == {"taxon": "123", "receipts": [{"query": "123"}, {"query": "456"}]}


def test_missing_sifts_gets_bounded_retry_from_the_fixed_original(tmp_path, monkeypatch):
    block = original()
    source = tmp_path / "source.cif"
    source.write_text(block.as_string(), encoding="utf-8")
    case = {"id": "holo:1ABC:sign", "pdb": "1ABC", "source_uri": str(source),
            "identity": {"source_sha256": hashlib.sha256(source.read_bytes()).hexdigest(),
                         "binding_instances": [["1.X", "X", "1"]]}}
    site = {2: {"author_chain": "A", "component": "GLY"}, 4: {"author_chain": "A", "component": "THR"}}
    monkeypatch.setattr(discovery.auto, "prepare_holo", lambda _: (
        {"binding_label": "X"}, (block, None, list("AGSTVL"), site, ["P12345"])))
    info = {"status": 404}
    monkeypatch.setattr(discovery.api, "uniprot_mappings", lambda *args: ({}, info))

    def accession_query(_, accession):
        assert accession == "P12345"
        return {"accession": accession, "hits": [{"identifier": "1ABC_1"}, {"identifier": "2DEF_1"}],
                "total_count": 2, "pages": [], "query": {"query": {"parameters": {"value": accession}}}}

    monkeypatch.setattr(discovery.api, "rcsb", accession_query)
    assert discovery.freeze_route(tmp_path, case)[1]["status"] == "NO_TARGET_CHAIN_MAPPING"
    route, outcome = discovery.freeze_route(tmp_path, case, recover_deposited_site=True)
    assert outcome["status"] == "HAS_CANDIDATES"
    assert route["identity_mode"] == discovery.DEPOSITED_SITE_MODE
    assert route["entities"] == {"2DEF": ["2DEF_1"]}
    assert route["sifts"] == info and route["mapping"] == {"mappings": []}
    with pytest.raises(ValueError, match="frozen input"):
        discovery.freeze_route(tmp_path, {**case, "identity": case["identity"] | {"source_sha256": "bad"}},
                               recover_deposited_site=True)



def test_peripheral_diagnostic_maps_residues_by_corroborated_deposited_positions():
    from apo_c_science import corroborated_site_mapping

    holo = {"site_residues": [{"author_chain": "A"}]}
    obs = {"author_chain": "B"}
    # Two observed constructs overlap in reference coordinates but use different label numbers.
    mapping = corroborated_site_mapping(holo, original(span=(1, 6)),
                                        original(span=(3, 8), alias="B"), obs, "P12345")
    assert mapping == {3: 1, 4: 2, 5: 3, 6: 4}
    assert corroborated_site_mapping(holo, original(), original(alias="B"), obs, "Q12345") == {}
