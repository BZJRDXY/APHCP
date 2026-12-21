"""End-to-end candidate indexing with a held copy and two different chain assignments."""
import gzip
import json
import sqlite3
import sys
import tempfile
import unittest
import zlib
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
import triplet_manifest as tm
from triplet_project import compact, project, select_records
from triplet_sources import checked, digest, dump, inputs, readonly, verify_assets
from verify_triplet_manifest import verify


def put(path, obj):
    path.parent.mkdir(exist_ok=True, parents=True)
    path.write_text(compact(obj), encoding="utf8")
    return dict(path=path.as_posix(), sha256=digest(path)[0])


def sql(path, schema, statements):
    c = sqlite3.connect(path)
    c.executescript(schema)
    for text, params in statements:
        c.execute(text, params)
    c.commit()
    c.close()
    return dict(path=path.as_posix(), sha256=digest(path)[0])


def fixture(root, same=False):
    sid = "holo:ABCD:fixture"
    target = [["1.L", "L", "1", "2", "X", "99", "LIG"]]
    chains = [["1.A", "A", "1"], ["1.B", "B", "1"]]
    raw = put(root / "raw" / "h.cif", ["holo"])
    apo = put(root / "raw" / "a.cif", ["apo"])
    assembly = put(root / "assembly.cif", ["assembly"])
    system = put(root / "system.cif", ["system"])
    identity = dict(pdb_id="ABCD", revision="1.0", assembly="1", model_scope=[1], binding_instances=chains,
                    source_sha256=raw["sha256"], target_residue_instances=target)
    mapping = put(root / "source_mapping.json", dict(pdb_id="ABCD", revision="1.0", assembly="1",
                  source_model=1, source_sha256=raw["sha256"], artifact=system,
                  binding_protein_instances=["1.A", "1.B"], partner_member_identities=target))
    h = dict(holo_identity=identity, holo_original=raw["path"], holo_source_mapping=mapping,
             holo_system=dict(system, scope="complete_assembly" if same else "system"),
             holo_assembly=dict(path=system["path"], qc=system) if same else None, holo_ligand_role="REVIEW",
             holo_target_members=[dict(component="LIG", instance="1.L", label_asym="L", author_chain="X",
                                       author_seq="99", observed_heavy_atom_names=["C"],
                                       observed_heavy_atoms=[dict(name="C", occupancy=1, element="C", xyz=[1, 2, 3])])])
    obs, records = [], []
    for i, (a, b) in enumerate([("1.D", "2.D"), ("1.D", "3.D"), ("2.D", "1.D")]):
        assignment = [["1.A", a], ["1.B", b]]
        obs.append(dict(assembly="1", model=1, instance=a, required_chain_assignment=assignment))
        records.append(dict(h, system_id=sid, candidate="WXYZ", apo_observation=obs[-1],
                            apo_original=dict(apo, revision="1.1"), apo_assembly=dict(path=assembly["path"], qc=assembly),
                            mapped_site=[dict(holo_instance=x, candidate_instance=y, holo_label_seq=3,
                                              candidate_label_seq=7, holo_component="GLY", candidate_component="GLY")
                                         for x, y in assignment]))
    receipt = put(root / "WXYZ.verified.json", dict(system_id=sid, pdb="WXYZ", records=records))
    approved = [obs[2], obs[0]]
    first = dict(pdb="WXYZ", eligible_instances=approved, receipt=receipt["path"])
    site = sql(root / "site.db", """create table structural(sid,origin,first_json,pairs,copies,binding,restriction);
        create table site_outcomes(sid,layer,structural_use);""", [
        ("insert into structural values(?,?,?,?,?,?,?)", (sid, "origin", compact(first), 1, 2, "path", "v1")),
        ("insert into site_outcomes values(?,?,?)", (sid, "complex", "STAGED_STRUCTURAL_ONLY"))])
    blob = zlib.compress(compact([approved, [], [[apo["path"], apo["sha256"], assembly["path"],
                                                 assembly["sha256"]]]]).encode())
    pair = sql(root / "pair.db", "create table pairs(sid,pdb,receipt_sha,copies,direct,is_first,evidence);", [
        ("insert into pairs values(?,?,?,?,?,?,?)", (sid, "WXYZ", receipt["sha256"], 2, 0, 1, blob))])
    files = [(raw, "COORDINATE"), (apo, "COORDINATE"), (assembly, "COORDINATE"),
             (system, "HOLO_SYSTEM"), (mapping, "HOLO_SOURCE_MAPPING"), (receipt, "PAIR_RECEIPT")]
    cat = sql(root / "cat.db", "create table files(path primary key,sha256,kind);", [
        ("insert into files values(?,?,?)", (f["path"], f["sha256"], kind)) for f, kind in files])
    idx = dict(site_index=site, pair_index=pair, catalog=dict(cat, paths=len(files)), sites=1,
               structural_firsts=1, pairs=1, copies=2)
    for name, rows, binding in [
        ("master", [[sid, "REVIEW", "ABCD", "1.0", raw["sha256"], system["path"], 1, "ccd:LIG", identity,
                     dict(system_cif=system, source_mmcif=raw, source_mapping=mapping), dict(topology="PASS")]],
         dict(receipt="master", site_index=site["sha256"])),
        ("quality", [[raw["sha256"], "ABCD", {}], [apo["sha256"], "WXYZ", {}]], dict(catalog=cat["sha256"]))]:
        path = root / (name + ".gz")
        with gzip.open(path, "wt", encoding="utf8") as f:
            for row in rows:
                f.write(compact(row) + "\n")
        dump(path.with_suffix(".json"), dict(binding, sha=digest(path)[0], rows=len(rows)))
    return idx, sid, records, approved


class TripletTest(unittest.TestCase):
    def setUp(self):
        self.t = tempfile.TemporaryDirectory()
        self.addCleanup(self.t.cleanup)
        self.root = Path(self.t.name)

    def test_qualification_by_exact_object(self):
        _, _, records, allowed = fixture(self.root)
        self.assertEqual(select_records(records, allowed), [2, 0])
        for rejected in [allowed + allowed[:1], [], [dict(allowed[0], assembly="2")]]:
            with self.assertRaises(ValueError):
                select_records(records, rejected)
        with self.assertRaises(ValueError):
            select_records(records + records[:1], allowed)

    def test_one_to_one_assignment(self):
        with self.assertRaises(ValueError):
            tm.chain_map(["A", "B"], dict(instance="X", required_chain_assignment=[["A", "X"], ["B", "X"]]))
        with self.assertRaises(ValueError):
            tm.chain_map(["A", "B"], dict(instance="X"))
        self.assertEqual(tm.chain_map(["A"], dict(instance="X", assembly="1", model=1))[0], [["A", "X"]])

    def test_orphan_and_duplicate_residue(self):
        row = ["A", 1, "1", "LYS", "X", 2, "2", "LYS"]
        tm.check_map([["A", "X"]], [row])
        for bad in ([], [row, row], [row[:4] + ["Y"] + row[5:]]):
            with self.assertRaises(ValueError):
                tm.check_map([["A", "X"]], bad)

    def test_closed_source_required(self):
        path = self.root / "final_closeout.json"
        obj = put(path, dict(state="RUNNING"))
        with self.assertRaises(ValueError):
            inputs(self.root, obj["sha256"])
        with self.assertRaises(ValueError):
            checked(path, "0" * 64)

    def test_damaged_file(self):
        idx, *_ = fixture(self.root)
        (self.root / "system.cif").write_bytes(b"changed")
        (self.root / "assembly.cif").unlink()
        report = self.root / "assets.json"
        with self.assertRaises(ValueError):
            verify_assets(idx, report, 2)
        self.assertEqual(len(json.loads(report.read_bytes())["errors"]), 2)

    def test_missing_target_atoms(self):
        idx, sid, records, _ = fixture(self.root)
        h = records[0]
        master = tm.load_master(self.root, idx, "master")[sid]
        h["holo_target_members"][0]["observed_heavy_atoms"][0]["xyz"][1] = float("nan")
        with self.assertRaisesRegex(ValueError, "Target atoms"):
            tm.check_holo(sid, h, master)

    def test_end_to_end_and_reuse(self):
        root = self.root
        idx, sid, *_ = fixture(root, same=True)
        dest = root / "out.sqlite"
        assets = root / "assets.json"
        verify_assets(idx, assets, 2)
        project(idx, root, 1)
        shard = root / "0000.z"
        stamp = shard.stat().st_mtime_ns
        project(idx, root, 1)
        self.assertEqual(shard.stat().st_mtime_ns, stamp)
        shard.write_bytes(b"corrupt")
        project(idx, root, 1)
        tm.build(idx, root, dest, "master", 0)
        result = verify(idx, dest, root, assets, "master", 1)
        self.assertEqual(result["counts"]["chain_set"], 1)
        self.assertEqual(result["counts"]["relation"], 2)
        self.assertEqual(result["counts"]["assignment"], 2)
        self.assertEqual(result["excluded_receipt_records"], 1)
        self.assertEqual(result["roles"], {"REVIEW": 1})
        self.assertEqual(result["coverage"]["assembly_is_system"], 1)
        handoff = put(root / "cloud_closeout/handoff/restore_index.json", idx)
        final = put(root / "final_closeout.json", dict(
            state="ACCEPTED", index_readback=True, unresolved_dependencies=0, sites=1,
            firsts=1, pairs=1, copies=2, restore_index_sha256=handoff["sha256"]))
        ticket = root / "acceptance.json"
        pin = put(ticket, dict(result, closeout_sha=final["sha256"]))["sha256"]
        self.assertEqual(tm.check_seal(dest, ticket, pin, root)["copies"], 2)
        with self.assertRaises(ValueError):
            tm.check_seal(dest, ticket, "0" * 64, root)
        with self.assertRaises(ValueError):
            tm.check_seal(root / "pair.db", ticket, pin, root)
        self.assertEqual(tm.lookup(dest, sid, "WXYZ", 0)["candidate"]["record_no"], 2)
        with self.assertRaises(ValueError):
            tm.lookup(dest, sid, "WXYZ", 2)
        (root / "WXYZ.verified.json").write_bytes(b"changed")
        with self.assertRaises(ValueError):
            tm.lookup(dest, sid, "WXYZ", 0)
        c = readonly(dest)
        with self.assertRaises(sqlite3.OperationalError):
            c.execute("delete from relation")
        c.close()


if __name__ == "__main__":
    unittest.main()
