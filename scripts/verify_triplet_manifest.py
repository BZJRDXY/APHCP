"""Verify all candidate keys, membership, provenance and dependencies. No publication."""
import argparse
import gzip
import json
import time
import zlib
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from triplet_manifest import (MAP_FIELDS, chain_map, check_holo, check_map, load_master, lookup,
                              read_aux, shard)
from triplet_project import compact, fingerprint, shard_groups
from triplet_sources import checked, digest, dump, inputs, readonly, require, source_args


def compare_slice(args):
    """Re-read the compact DB against both the approval index and the extracted receipt records."""
    path, folder, idx, position, group, expected_hash, first_hid = args
    data, sha = shard(folder, position, idx, group, 0)
    require(sha == expected_hash, "Changed projection")
    c = readonly(path)
    source = readonly(idx["pair_index"]["path"])
    catalog = readonly(idx["catalog"]["path"])
    stats = Counter()
    last_hid = first_hid + len(group) - 1
    pair_rows = iter(c.execute("""
        select p.pid,p.hid,e.pdb,e.revision,lower(hex(p.receipt_sha)),p.first_pair,
        f.path,lower(hex(f.sha)),lower(hex(e.sha)) from pair p
        join experiment e on e.eid=p.exp_id join asset f on f.fid=p.source_id
        where p.hid between ? and ? order by p.pid""", (first_hid, last_hid)))
    low, high = c.execute("select min(pid),max(pid) from pair where hid between ? and ?",
                          (first_hid, last_hid)).fetchone()
    rel = iter(c.execute("""
        select r.pid,r.qualified_no,r.record_no,cs.assembly,cs.model,cs.chains,a.observation,a.correspondence,
        m.n,m.residues,f.path,lower(hex(f.sha)),r.resolution,r.r_free,r.annotation,cs.exp_id=p.exp_id
        from relation r join pair p on p.pid=r.pid join chain_set cs on cs.cid=r.cid
        join assignment a on a.aid=r.aid join residue_map m on m.mid=r.mid
        join asset f on f.fid=r.assembly_id where r.pid between ? and ? order by r.pid,r.qualified_no""",
                         (low, high)))
    for offset, (sid, h, extracted) in enumerate(data):
        first = group[offset][1]
        hid = first_hid + offset
        check = c.execute("""select h.sid,h.role,lower(hex(h.member_sha)),f.path,lower(hex(f.sha)),h.receipt_dir
            from holo h left join asset f on f.fid=h.assembly_id where h.hid=?""", (hid,)).fetchone()
        ha = h["holo_assembly"]
        require(check == (sid, h["holo_ligand_role"], fingerprint(h["holo_target_members"]),
                          ha["path"] if ha else None, ha["qc"]["sha256"] if ha else "",
                          Path(first["receipt"]).parent.as_posix()), "Holo projection " + sid)
        chains = check_holo(sid, h, _MASTER[sid]) if _MASTER is not None else [
            b[0] for b in h["holo_identity"]["binding_instances"]]
        approved = source.execute("""select pdb,receipt_sha,copies,direct,is_first,evidence
            from pairs where sid=? order by pdb""", (sid,)).fetchall()
        require(len(approved) == len(extracted), "Missing pair " + sid)
        for original, projection in zip(approved, extracted):
            pdb, pin, copies, direct, is_first, evidence = original
            eligible, strict, deps = json.loads(zlib.decompress(evidence))
            pp, rpin, was_first, revision, files, rows = projection
            require((pdb, pin, is_first, deps) == (pp, rpin, was_first, files)
                    and len(rows) == copies == len(eligible) and not direct and not strict,
                    "Approval mismatch " + sid + pdb)
            require((pdb == first["pdb"]) == bool(is_first), "First pair status")
            if is_first:
                require(eligible == first["eligible_instances"], "First copy set")
            item = next(pair_rows)
            pid = item[0]
            require(item[1:] == (hid, pdb, revision, pin, is_first, deps[0][0], deps[0][1], deps[0][1]),
                    "Wrong pair or source " + sid + pdb)
            locator = check[-1] + "/" + pdb + ".verified.json"
            require(catalog.execute("select kind,sha256 from files where path=?", (locator,)).fetchone()
                    == ("PAIR_RECEIPT", pin), "Unbound receipt " + sid + pdb)
            assets = {d[2]: d[3] for d in deps}
            touched, ordinals = set(), set()
            for i, (number, obs, af, mapped, resolution, rf, annotation) in enumerate(rows):
                require(number >= 0 and number not in ordinals and eligible[i] == obs, "Unapproved or repeated copy")
                ordinals.add(number)
                assignment, aset = chain_map(chains, obs)
                check_map(assignment, mapped)
                touched.add(af)
                expect = (pid, i, number, str(obs["assembly"]), obs["model"], compact(aset), compact(obs),
                          compact(assignment), len(mapped), compact(mapped), af, assets[af],
                          resolution, rf, annotation, 1)
                require(next(rel) == expect, f"Copy projection {sid} {pdb} {i}")
                stats["copies"] += 1
                stats["mapped_residues"] += len(mapped)
                stats["multiple_chains"] += int(len(aset) > 1)
            require(touched == set(assets), "Assembly coverage")
            stats["pairs"] += 1
        stats["sites"] += 1
        stats["target_members"] += len(h["holo_target_members"])
        stats["observed_target_atoms"] += sum(len(t["observed_heavy_atoms"]) for t in h["holo_target_members"])
        stats["assembly_is_system"] += int(bool(ha and ha["path"] == h["holo_system"]["path"]))
    require(next(rel, None) is None and next(pair_rows, None) is None, "Extra pair/copy")
    for connection in (c, source, catalog):
        connection.close()
    return stats


_MASTER = None


def init_worker(folder, idx, pin):
    global _MASTER
    _MASTER = load_master(folder, idx, pin)


def check_sites(c, idx, folder, pin):
    master = load_master(folder, idx, pin)
    site = readonly(idx["site_index"]["path"])
    src = site.execute("""select sid,layer,origin,binding,restriction,pairs,copies,structural_use from structural
                        join site_outcomes using(sid) order by sid""")
    for row in c.execute("""
        select h.sid,h.layer,h.origin,h.binding,h.restriction,h.catalog_status,e.pdb,e.revision,lower(hex(e.sha)),
               sys.path,h.label_mask,h.chemistry,h.identity_json,hm.path,lower(hex(hm.sha)),sf.path,lower(hex(sf.sha)),
               lower(hex(sys.sha)),h.qc,h.hid
        from holo h join experiment e on e.eid=h.exp_id join asset hm on hm.fid=h.mapping_id
        join asset sf on sf.fid=h.source_id join asset sys on sys.fid=h.system_id order by h.sid"""):
        original = next(src)
        require(original[:5] == row[:5] and original[7] == "STAGED_STRUCTURAL_ONLY", "Use or site changed")
        sid = row[0]
        n = c.execute("""select count(distinct p.pid),count(*),count(distinct case when p.first_pair=1 then p.pid end)
                        from pair p join relation r on r.pid=p.pid where p.hid=?""", (row[-1],)).fetchone()
        require(n == (original[5], original[6], 1), "Site counts " + sid)
        facts = master.pop(sid)
        files = facts[-2]
        require(row[5:12] == tuple(facts[:7]) and row[12:] == (
            compact(facts[7]), files["source_mapping"]["path"], files["source_mapping"]["sha256"],
            files["source_mmcif"]["path"], facts[3], files["system_cif"]["sha256"],
            compact(facts[-1]), row[-1]), "Master readback " + sid)
    require(next(src, None) is None and not master, "Missing site")
    require(site.execute("select count(*) from site_outcomes").fetchone()[0] == idx["sites"], "Denominator")
    require(site.execute("""select count(*) from site_outcomes where structural_use='STAGED_STRUCTURAL_ONLY'""")
            .fetchone()[0] == idx["structural_firsts"], "Unaccounted structural site")
    site.close()


def check_sources(c, idx, folder, assets):
    cat = readonly(idx["catalog"]["path"])
    counts = dict(cat.execute("select kind,count(*) from files group by kind"))
    require(counts.pop("PAIR_RECEIPT") == idx["pairs"] and sum(counts.values()) + idx["pairs"] ==
            idx["catalog"]["paths"], "Catalog counts")
    require(not assets["errors"] and assets["counts"] == counts
            and assets["catalog"] == idx["catalog"]["sha256"], "Incomplete physical audit")
    expected = cat.execute("select path,sha256,kind from files where kind!='PAIR_RECEIPT' order by path")
    for row in c.execute("select path,lower(hex(sha)),kind from asset order by fid"):
        require(next(expected) == row, "Asset locator")
    require(next(expected, None) is None, "Missing asset")
    cat.close()
    qpath = folder / "quality.gz"
    read_aux(qpath, "catalog", idx["catalog"]["sha256"])
    with gzip.open(qpath, "rt", encoding="utf8") as f:
        q = {sha: (entry, compact(vals)) for sha, entry, vals in map(json.loads, f)}
    for sha, pdb, vals in c.execute("select lower(hex(sha)),pdb,quality from experiment"):
        require(q[sha] == (pdb, vals), "Experiment provenance")
    p = readonly(idx["pair_index"]["path"])
    require(p.execute("select count(*),sum(copies),sum(is_first),sum(direct) from pairs").fetchone()
            == (idx["pairs"], idx["copies"], idx["structural_firsts"], 0), "Frozen pair totals")
    p.close()


def verify(idx, path, folder, assets_path, pin, workers):
    start = time.monotonic()
    built = json.loads(path.with_suffix(".build.json").read_bytes())
    checked(path, built["sha256"])
    for k in ("site_index", "pair_index", "catalog"):
        checked(idx[k]["path"], idx[k]["sha256"])
    c = readonly(path)
    meta = {k: json.loads(v) for k, v in c.execute("select * from metadata")}
    require(meta["source"] == idx and meta["master"] == pin and meta["mapping_fields"] == MAP_FIELDS
            and meta["schema"] == 1 and meta["scope"] == "STRUCTURAL_ONLY", "Wrong snapshot or format")
    proj = folder / "projection.json"
    checked(proj, meta["projection"])
    report = json.loads(proj.read_bytes())
    require(not report["errors"] and report["sites"] == idx["structural_firsts"] and
            report["pairs"] == idx["pairs"], "Incomplete source projection")
    assets = json.loads(assets_path.read_bytes())
    stats = Counter()
    groups = list(shard_groups(idx))
    require(len(groups) == len(report["shards"]), "Wrong number of partitions")
    args = []
    offset = 1
    for i, group in enumerate(groups):
        args.append((path, folder, idx, i, group, report["shards"][i], offset))
        offset += len(group)
    with ProcessPoolExecutor(max_workers=workers, initializer=init_worker, initargs=(folder, idx, pin)) as pool:
        results = pool.map(compare_slice, args)
        check_sources(c, idx, folder, assets)
        check_sites(c, idx, folder, pin)
        print("sites_and_assets", round(time.monotonic() - start, 2), flush=True)
        require(c.execute("pragma integrity_check").fetchall() == [("ok",)], "Database integrity")
        require(c.execute("pragma foreign_key_check").fetchone() is None, "Foreign keys")
        for i, item in enumerate(results):
            stats.update(item)
            if i % 50 == 0:
                print(i, stats["copies"], round(time.monotonic() - start, 2), flush=True)
    require((stats["sites"], stats["pairs"], stats["copies"]) ==
            (idx["structural_firsts"], idx["pairs"], idx["copies"]), "Totals")
    counts = {t: c.execute(f"select count(*) from {t}").fetchone()[0] for t in
              ("asset", "holo", "pair", "relation", "experiment", "chain_set", "assignment", "residue_map")}
    require(counts["relation"] == stats["copies"] and counts["pair"] == stats["pairs"]
            and counts["holo"] == stats["sites"], "Table sizes")
    counts["apo_originals"] = c.execute("select count(distinct exp_id) from pair").fetchone()[0]
    counts["holo_originals"] = c.execute("select count(distinct exp_id) from holo").fetchone()[0]
    counts["chemistries"] = c.execute("select count(distinct chemistry) from holo").fetchone()[0]
    counts["shared_dirs"] = c.execute("select count(*)-count(distinct receipt_dir) from holo").fetchone()[0]
    require(counts["shared_dirs"] == 0, "Ambiguous receipt path")
    layers = c.execute("""select h.layer,count(distinct h.hid),count(distinct p.pid),count(*)
        from relation r join pair p on p.pid=r.pid join holo h on h.hid=p.hid group by h.layer""").fetchall()
    roles = dict(c.execute("select role,count(*) from holo group by role"))
    # Exercise public view and original, zero-based record addressing across all production layers.
    witness = {}
    for layer, *_ in layers:
        sid, pdb, i = c.execute("select sid,apo_pdb,qualified_no from candidates where layer=? limit 1",
                                (layer,)).fetchone()
        rec = lookup(path, sid, pdb, i)
        require(rec["candidate"]["target_evidence_sha"] == fingerprint(rec["evidence"]["holo_target_members"]),
                "Target re-read")
        witness[layer] = True
    c.close()
    checked(path, built["sha256"])
    return dict(state="VERIFIED_STRUCTURAL_CANDIDATES", elapsed_s=round(time.monotonic() - start, 3),
                finished=time.time(), sha256=built["sha256"], bytes=built["bytes"], counts=counts, layers=layers,
                roles=roles, coverage=dict(stats), excluded_receipt_records=report["excluded"],
                witnesses=witness, catalog_paths=idx["catalog"]["paths"], physical_asset_bytes=assets["bytes"],
                receipt_bytes=report["receipt_bytes"], strict_direct_unbound=0,
                input_pins={k: idx[k]["sha256"] for k in ("site_index", "pair_index", "catalog")},
                master_pin=pin, verification_code=digest(Path(__file__))[0])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    source_args(parser)
    parser.add_argument("--database", type=Path, required=True)
    parser.add_argument("--scratch", type=Path, required=True)
    parser.add_argument("--assets", type=Path, required=True)
    parser.add_argument("--master-sha", required=True)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--report", type=Path, required=True)
    opts = parser.parse_args()
    require(not opts.report.exists(), "Choose a new verification report path")
    result = verify(inputs(opts.root, opts.closeout_sha), opts.database, opts.scratch, opts.assets,
                    opts.master_sha, opts.workers)
    result["closeout_sha"] = opts.closeout_sha
    dump(opts.report, result)
    print(result)
