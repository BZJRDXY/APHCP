"""Regression covers known failure modes in scale-readiness repair."""
from types import SimpleNamespace

import gemmi
import pytest

from apo_batch_release import continuation_plan
from apo_batch_queue import window_disk_bytes
from apo_c_assembly_cache import shared_assembly
from apo_c_complex_pilot import COMPOSITE_SOURCE_EXACT, DepositedChain, chain_alignment_evidence
from apo_c_discovery_routes import composite_source_taxa
from apo_c_pilot import sha
from apo_c_standard_discovery import archive_candidates, bounded_title_order, sequence_key, sqlite3


def test_composite_source_rejects_partial_match_or_unanchored_construct():
    block = gemmi.cif.read_string("""data_test
loop_
_entity_src_gen.entity_id
_entity_src_gen.pdbx_gene_src_ncbi_taxonomy_id
_entity_src_gen.pdbx_host_org_ncbi_taxonomy_id
1 '10090, 9606' 562
2 '10090, unknown' 562
3 '10090, 9606' 562
3 '10090, 562' 562
""").sole_block()
    taxa = composite_source_taxa(block, "1")
    assert taxa == (9606, 10090)
    assert composite_source_taxa(block, "2") == composite_source_taxa(block, "3") == ()
    seq = tuple("MAGTLQDASR" * 5)
    monomers = tuple("MET ALA GLY THR LEU GLN ASP ALA SER ARG".split() * 5)
    x = DepositedChain(None, seq, monomers, {}, "1", "A", None, (), None, taxa)
    y = x._replace(entity="2", author="X")
    assert chain_alignment_evidence(x, y, {4, 8}, allow_aligned_register=True)[1] == COMPOSITE_SOURCE_EXACT
    for broken in (y._replace(composite_taxa=(9606, 562)), y._replace(composite_taxa=()),
                   y._replace(monomers=monomers[:-1] + ("ASN",))):
        assert chain_alignment_evidence(x, broken, {4, 8}, allow_aligned_register=True)[0] is None


def test_standard_sequence_proposals_keep_joint_receptor_and_reference_binding(tmp_path):
    catalog = tmp_path / "catalog.sqlite"
    archive = tmp_path / "index.sqlite"
    with sqlite3.connect(catalog) as db:
        db.executescript("CREATE TABLE pdb_entry(id PRIMARY KEY,title);CREATE TABLE run_item(pdb_id,stage,status);")
        db.executemany("INSERT INTO pdb_entry VALUES (?,?)", [("1AAA", "bound"), ("2BBB", "apo form"), ("3CCC", "unbound")])
        db.executemany("INSERT INTO run_item VALUES (?,'FIXED_SOURCE','PASS')", [("1AAA",), ("2BBB",)])
        assert bounded_title_order(db, ["1AAA", "2BBB", "3CCC"], 2, 1) == ["1AAA", "3CCC", "2BBB"]
    with sqlite3.connect(archive) as db:
        db.executescript("PRAGMA user_version=1;CREATE TABLE sequence_chain(sequence_hash,pdb,entity);"
                         "CREATE TABLE accession_chain(accession,pdb,entity);")
        db.executemany("INSERT INTO sequence_chain VALUES (?,?,?)", [
            (sequence_key("G" * 42), "1AAA", "3"),
            (sequence_key("G" * 42), "2BBB", "1"),
            (sequence_key("A" * 43), "2BBB", "2"),
            (sequence_key("G" * 42), "3CCC", "1"),
            (sequence_key("A" * 43), "3CCC", "2"),
        ])
    block = gemmi.cif.read_string(
        "data_test\nloop_\n_entity_poly.entity_id\n_entity_poly.pdbx_seq_one_letter_code_can\n1 " +
        "G" * 42 + "\n2 " + "A" * 43 + "\n"
    ).sole_block()
    chains = {f"1.{x}": SimpleNamespace(entity=str(x), sequence=("X",), accession=None) for x in (1, 2)}
    registration = {"path": str(archive), "sha256": sha(archive)}
    assert archive_candidates(registration, catalog, block, chains, "0ZZZ") == (
        {"2BBB": ["2BBB_1", "2BBB_2"]}, ["2BBB"]
    )
    with pytest.raises(ValueError, match="SHA-256"):
        archive_candidates(dict(registration, sha256="0" * 64), catalog, block, chains, "0ZZZ")


def test_shared_assembly_reopens_same_file_and_detects_damage(tmp_path):
    calls = []
    def official_exporter(_, assembly, p):
        calls.append(assembly)
        p.write_text("fixed measured coordinates\n")
        return {"sha256": sha(p)}

    source = {"sha256": "a" * 64, "revision": "1.1"}
    first = shared_assembly(tmp_path, source, "1ABC", "1", 1, None, official_exporter)
    assert first == shared_assembly(tmp_path, source, "1ABC", "1", 1, None, official_exporter)
    assert calls == ["1"]
    before = window_disk_bytes(tmp_path)
    assert before > 0
    from pathlib import Path
    Path(first["path"]).write_text("changed measured coordinates\n")
    with pytest.raises((RuntimeError, ValueError)):
        shared_assembly(tmp_path, source, "1ABC", "1", 1, None, official_exporter)


def test_continuation_keeps_existing_first_and_tracks_scientific_hold():
    p = continuation_plan([
        {"system_id":"holo:1AAA:x","state":"QUALIFIED_COMPLETE","discovery":"HAS_JOINT_CANDIDATES",
         "continuation":["source_or_readback","assignment_budget"]},
        {"system_id":"holo:2AAA:y","state":"ZERO_JOINT_CANDIDATES","discovery":"ZERO_JOINT_CANDIDATES",
         "continuation":[]},
        {"system_id":"holo:3AAA:z","state":"INDEPENDENT_HOLD","discovery":"HAS_JOINT_CANDIDATES",
         "continuation":[]},
    ], "a"*64, "b"*64)
    assert p["tasks"][0]["preserve_released_first"]
    assert p["tasks"][0]["actions"] == ["recover_source_or_readback","continue_chain_assignments"]
    assert p["tasks"][1]["actions"] == ["recheck_on_new_archive"]
    assert p["tasks"][2]["actions"] == ["review_scientific_evidence"]


def test_archive_recovers_proposals_during_accession_api_outage(monkeypatch, tmp_path):
    import requests
    import apo_c_complete_site as complete

    chain = SimpleNamespace(accession="P00001", entity="1", author="A",
                            reference={5: 5}, taxon="9606", sequence=tuple("A" * 45))
    case = {"identity": {"pdb_id": "1ABC", "binding_instances": [["1.A", "A", "1"]]}}
    view = [None, {"1.A": chain}, None, None, None, {("1.A", 5)}]
    monkeypatch.setattr(complete, "holo_case", lambda *a, **k: (case, None, None, view))
    monkeypatch.setattr(complete, "aligned_register_enabled", lambda *_: True)
    monkeypatch.setattr(complete, "read_json", lambda *_: {"archived_chain_index": {"x": 1}, "catalog": "fixed"})
    monkeypatch.setattr(complete, "uniprot_mappings", lambda *_: ({}, {}))
    def outage(*_):
        raise requests.ConnectionError("injected outage")

    monkeypatch.setattr(complete, "rcsb", outage)
    monkeypatch.setattr(complete, "exact_deposited_sequence_query", outage)
    monkeypatch.setattr(complete, "archive_candidates", lambda *_: ({"2DEF": ["2DEF_1"]}, ["2DEF"]))
    ans = complete.discover_complete(tmp_path, "holo:1ABC:stub")
    assert ans["candidate_order"] == ["2DEF"] and ans["archived_chain_proposals"]
    assert ans["accession_query_errors"] and ans["sequence_query_errors"]
    monkeypatch.setattr(complete, "archive_candidates", lambda *_: ({}, []))
    with pytest.raises(requests.ConnectionError):
        complete.discover_complete(tmp_path, "holo:1ABC:stub")


def test_archived_sqlite_replacement_with_preserved_mtime_is_reverified(tmp_path):
    import os
    from contextlib import closing

    from apo_c_standard_discovery import checked_index

    live = tmp_path / "live.sqlite"
    wrong = tmp_path / "replaced.sqlite"
    for path, value in ((live, "A"), (wrong, "B")):
        with closing(sqlite3.connect(path)) as db, db:
            db.executescript("PRAGMA user_version=1;CREATE TABLE state(v TEXT);")
            db.execute("INSERT INTO state VALUES (?)", (value,))
    pin = {"path": str(live), "sha256": sha(live)}
    assert checked_index(pin) == live
    old_time = live.stat()
    assert wrong.stat().st_size == old_time.st_size
    os.utime(wrong, ns=(old_time.st_atime_ns, old_time.st_mtime_ns))
    wrong.replace(live)
    with pytest.raises(ValueError, match="SHA-256"):
        checked_index(pin)
