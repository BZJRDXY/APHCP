"""Build a lossless relation index. Coordinates and evidence stay at the pinned sources."""
import argparse
import gzip
import json
import math
import os
import sqlite3
import time
import zlib
from pathlib import Path

from triplet_project import compact, fingerprint, mapping_rows, read_json, shard_groups, shard_pin
from triplet_sources import checked, digest, dump, inputs, readonly, require, source_args


SCHEMA = """
create table metadata(key text primary key, value text not null) without rowid;
create table asset(fid integer primary key, path text not null, sha blob not null, kind text not null);
create table experiment(eid integer primary key, pdb text not null, revision text not null,
    sha blob not null, quality text, unique(pdb,revision,sha));
create table holo(hid integer primary key, sid text not null unique, layer text not null,
    origin text not null, binding text not null, restriction text not null, receipt_dir text not null,
    role text not null, catalog_status text not null, label_mask integer not null, chemistry text not null,
    identity_json text not null, qc text not null, exp_id integer not null references experiment,
    source_id integer not null references asset, system_id integer not null references asset,
    mapping_id integer not null references asset, assembly_id integer references asset,
    member_sha blob not null);
create table pair(pid integer primary key, hid integer not null references holo,
    exp_id integer not null references experiment, source_id integer not null references asset,
    receipt_sha blob not null, first_pair integer not null check(first_pair in (0,1)));
create table chain_set(cid integer primary key, exp_id integer not null references experiment,
    assembly text not null, model integer not null, chains text not null);
create table assignment(aid integer primary key, observation text not null, correspondence text not null);
create table residue_map(mid integer primary key, n integer not null, residues text not null);
create table relation(pid integer not null references pair, qualified_no integer not null,
    record_no integer not null, cid integer not null references chain_set, aid integer not null references assignment,
    mid integer not null references residue_map, assembly_id integer not null references asset,
    annotation text, resolution real, r_free real, primary key(pid,qualified_no)) without rowid;
create view candidates as
 select h.sid, h.layer, h.origin, h.role, h.catalog_status, h.chemistry, h.label_mask,
  he.pdb as holo_pdb,he.revision as holo_revision,lower(hex(he.sha)) as holo_sha,
  hs.path as holo_path, sys.path as system_cif, lower(hex(sys.sha)) as system_sha,
  hm.path as source_mapping, lower(hex(hm.sha)) as source_mapping_sha,
  ha.path as holo_assembly_path, case when ha.fid is not null then lower(hex(ha.sha)) end as holo_assembly_sha,
  h.identity_json as holo_identity,lower(hex(h.member_sha)) as target_evidence_sha, h.qc as holo_qc, he.quality as holo_quality,
  ae.pdb as apo_pdb, ae.revision as apo_revision,lower(hex(ae.sha)) as apo_sha,
  src.path as apo_path, ae.quality as apo_quality, ap.path as apo_assembly_path,
  lower(hex(ap.sha)) as apo_assembly_sha,c.assembly as apo_assembly,c.model as apo_model,
  c.chains as apo_chains, a.observation,a.correspondence,m.residues as mapped_site,m.n as pocket_residues,
  p.first_pair,r.qualified_no,r.record_no,r.annotation,r.resolution,r.r_free,
  h.receipt_dir || '/' || ae.pdb || '.verified.json' as receipt,lower(hex(p.receipt_sha)) as receipt_sha,
  h.binding,h.restriction,'STAGED_STRUCTURAL_ONLY' as structural_use,0 as direct_unbound,
  p.pid,c.cid,r.aid,r.mid
 from relation r join pair p on p.pid=r.pid join holo h on h.hid=p.hid
 join experiment he on he.eid=h.exp_id join experiment ae on ae.eid=p.exp_id
 join asset hs on hs.fid=h.source_id join asset sys on sys.fid=h.system_id
 join asset hm on hm.fid=h.mapping_id left join asset ha on ha.fid=h.assembly_id
 join asset src on src.fid=p.source_id join asset ap on ap.fid=r.assembly_id
 join chain_set c on c.cid=r.cid join assignment a on a.aid=r.aid join residue_map m on m.mid=r.mid;
"""
INDEXES = """
create unique index by_system on pair(hid,exp_id);
create unique index first_for_system on pair(hid) where first_pair=1;
create index by_apo on pair(exp_id,hid);
create index by_chains on relation(cid,pid);
create index by_chemistry on holo(chemistry,hid);
create index sets_by_apo on chain_set(exp_id);
analyze;
"""
MAP_FIELDS = ["holo_instance", "holo_label_seq", "holo_author_seq", "holo_component",
              "candidate_instance", "candidate_label_seq", "candidate_author_seq", "candidate_component"]


def read_aux(path, key, expected):
    report = json.loads(path.with_suffix(".json").read_bytes())
    require(report[key] == expected, "Stale auxiliary file " + path.name)
    checked(path, report["sha"])
    return report


def load_master(folder, idx, master_sha):
    path = folder / "master.gz"
    report = read_aux(path, "receipt", master_sha)
    require(report["site_index"] == idx["site_index"]["sha256"], "Wrong master subset")
    with gzip.open(path, "rt", encoding="utf-8") as f:
        members = {row[0]: row[1:] for row in map(json.loads, f)}
    require(len(members) == report["rows"] == idx["structural_firsts"], "Holo coverage")
    return members


def check_holo(sid, h, master):
    status, pdb, rev, sha, path, mask, chemistry, identity, files, qc = master
    require(identity == h["holo_identity"] and chemistry and mask and
            (pdb, rev, sha, path) == (identity["pdb_id"], identity["revision"],
                                     identity["source_sha256"], h["holo_system"]["path"]), "Master identity " + sid)
    require(files["source_mapping"] == h["holo_source_mapping"] and
            files["source_mmcif"]["path"] == h["holo_original"] and files["source_mmcif"]["sha256"] == sha and
            files["system_cif"]["sha256"] == h["holo_system"]["sha256"], "Master files " + sid)
    require(qc and all(v == "PASS" for v in qc.values()), "Master QC " + sid)
    require(h["holo_ligand_role"] == ("PASS" if status == "REGISTERED" else "REVIEW"), "Role " + sid)
    members = h["holo_target_members"]
    got = sorted((t["instance"], t["label_asym"], t["author_chain"], str(t["author_seq"]), t["component"])
                 for t in members)
    expected = sorted((t[0], t[1], t[4], str(t[5]), t[6]) for t in identity["target_residue_instances"])
    require(got and got == expected, "Target members " + sid)
    for t in members:
        atoms = t["observed_heavy_atoms"]
        require(atoms and {a["name"] for a in atoms} == set(t["observed_heavy_atom_names"])
                and all(a["element"] and a["occupancy"] > 0 and len(a["xyz"]) == 3
                        and all(map(math.isfinite, a["xyz"])) for a in atoms), "Target atoms " + sid)
    chains = [a[0] for a in identity["binding_instances"]]
    require(len(set(chains)) == len(chains) > 0, "Holo receptor " + sid)
    return chains


def chain_map(chains, obs):
    assignment = obs.get("required_chain_assignment")
    if assignment is None:
        require(len(chains) == 1, "Missing chain assignment")
        assignment = [[chains[0], obs["instance"]]]
    left, right = zip(*assignment)
    require(sorted(chains) == sorted(left) and len(set(right)) == len(right)
            and obs["instance"] in right and obs["assembly"] and int(obs["model"]) > 0, "Invalid chain bijection")
    return assignment, tuple(sorted(right))


def check_map(assignment, rows):
    allowed = set(map(tuple, assignment))
    seen, left, right = set(), set(), set()
    for h, hi, _, hc, a, ai, _, ac in rows:
        if h is None and a is None and len(assignment) == 1:
            h, a = assignment[0]
        require((h, a) in allowed and hi and ai and hc and ac, "Unbound pocket residue")
        require((h, hi) not in left and (a, ai) not in right, "Repeated pocket residue")
        seen.add((h, a))
        left.add((h, hi))
        right.add((a, ai))
    require(seen == allowed, "Chain with no mapped pocket residues")


def shard(folder, i, idx, group, timeout):
    path = folder / f"{i:04}.z"
    meta = path.with_suffix(".json")
    start = time.monotonic()
    while not meta.exists() and time.monotonic() - start < timeout:
        time.sleep(2)
    report = json.loads(meta.read_bytes())
    require(report["pin"] == shard_pin(idx, group) and not report["errors"], f"Incomplete shard {i}")
    checked(path, report["sha"])
    data = json.loads(zlib.decompress(path.read_bytes()))
    require([r[0] for r in data] == [g[0] for g in group], f"Changed membership {i}")
    return data, report["sha"]


class IndexBuilder:
    def __init__(self, conn, idx):
        self.conn = conn
        self.counts = dict(holo=0, pair=0, relation=0)
        self.experiments, self.maps, self.sets, self.assignments = {}, {}, {}, {}
        self.files = {}
        cat = readonly(idx["catalog"]["path"])
        for i, (path, sha, kind) in enumerate(cat.execute(
                "select path,sha256,kind from files where kind!='PAIR_RECEIPT' order by path"), 1):
            self.files[path] = (i, sha, kind)
        cat.close()
        conn.executemany("insert into asset values(?,?,?,?)",
                         ((i, p, bytes.fromhex(sha), kind) for p, (i, sha, kind) in self.files.items()))
        c = readonly(idx["site_index"]["path"])
        self.sites = {row[0]: row[1:] for row in c.execute(
            """select sid,layer,origin,binding,restriction,first_json,pairs,copies from structural
            join site_outcomes using(sid) where structural_use='STAGED_STRUCTURAL_ONLY'""")}
        c.close()

    def asset(self, path, sha, kind="COORDINATE"):
        key, expected, actual = self.files[path]
        require((expected, actual) == (sha, kind), f"Wrong dependency {path}")
        return key

    def experiment(self, pdb, revision, sha):
        require(pdb and revision and len(sha) == 64, "Missing source")
        key = (pdb, revision, sha)
        return self.experiments.setdefault(key, len(self.experiments) + 1)

    def add(self, sid, h, pairs, master):
        layer, origin, binding, restriction, first, n, copies = self.sites.pop(sid)
        first = json.loads(first)
        chains = check_holo(sid, h, master)
        status, pdb, rev, sha, path, mask, chemistry, identity, files, qc = master
        ex = self.experiment(pdb, rev, sha)
        source = self.asset(h["holo_original"], sha)
        system = self.asset(path, h["holo_system"]["sha256"], "HOLO_SYSTEM")
        mapping = self.asset(files["source_mapping"]["path"], files["source_mapping"]["sha256"], "HOLO_SOURCE_MAPPING")
        ha = h["holo_assembly"]
        assembly = None
        if ha:
            same_system = ha["path"] == path and h["holo_system"]["scope"] == "complete_assembly"
            assembly = self.asset(ha["path"], ha["qc"]["sha256"],
                                  "HOLO_SYSTEM" if same_system else "HOLO_ASSEMBLY")
        self.counts["holo"] += 1
        hid = self.counts["holo"]
        self.conn.execute("insert into holo values(?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
                          (hid, sid, layer, origin, binding, restriction, Path(first["receipt"]).parent.as_posix(),
                           h["holo_ligand_role"], status, mask, chemistry, compact(identity), compact(qc),
                           ex, source, system, mapping, assembly, bytes.fromhex(fingerprint(h["holo_target_members"]))))
        require(len(pairs) == n and [a[0] for a in pairs if a[2]] == [first["pdb"]], "Pair coverage " + sid)
        relations = []
        for apo, receipt, is_first, version, deps, records in pairs:
            originals = {(d[0], d[1]) for d in deps}
            require(len(originals) == 1, "Mixed originals")
            original, digest_ = originals.pop()
            eid = self.experiment(apo, version, digest_)
            raw = self.asset(original, digest_)
            assembled = {d[2]: self.asset(d[2], d[3]) for d in deps}
            self.counts["pair"] += 1
            pid = self.counts["pair"]
            self.conn.execute("insert into pair values(?,?,?,?,?,?)",
                              (pid, hid, eid, raw, bytes.fromhex(receipt), is_first))
            for ordinal, (record, obs, file, rows, res, rf, ann) in enumerate(records):
                mapping_, aset = chain_map(chains, obs)
                key = (eid, obs["assembly"], obs["model"], aset)
                cid = self.sets.setdefault(key, len(self.sets) + 1)
                aid = self.assignments.setdefault((compact(obs), compact(mapping_)), len(self.assignments) + 1)
                map_key = compact(rows)
                if map_key not in self.maps:
                    mid = self.maps[map_key] = len(self.maps) + 1
                    self.conn.execute("insert into residue_map values(?,?,?)", (mid, len(rows), map_key))
                relations.append((pid, ordinal, record, cid, aid, self.maps[map_key], assembled[file], ann, res, rf))
        self.conn.executemany("insert into relation values(?,?,?,?,?,?,?,?,?,?)", relations)
        require(len(relations) == copies, "Copy coverage " + sid)
        self.counts["relation"] += len(relations)

    def finish(self, quality):
        require(not self.sites, "Incomplete site join")
        self.conn.executemany("insert into chain_set values(?,?,?,?,?)",
                              ((v, eid, asm, model, compact(chains))
                               for (eid, asm, model, chains), v in self.sets.items()))
        self.conn.executemany("insert into assignment values(?,?,?)",
                              ((v, a, b) for (a, b), v in self.assignments.items()))
        for (pdb, rev, sha), eid in self.experiments.items():
            entry, values = quality[sha]
            require(entry == pdb, "Deposited entry mismatch " + pdb)
            self.conn.execute("insert into experiment values(?,?,?,?,?)",
                              (eid, pdb, rev, bytes.fromhex(sha), compact(values)))


def build(idx, folder, output, master_sha, timeout):
    start = time.monotonic()
    for k in ("site_index", "pair_index", "catalog"):
        checked(idx[k]["path"], idx[k]["sha256"])
    master = load_master(folder, idx, master_sha)
    tmp = output.with_name(output.name + f".{os.getpid()}.building")
    require(not output.exists() and not tmp.exists(), "Destination in use")
    conn = sqlite3.connect(tmp)
    # Only the unpublished scratch DB is disposable. No changes to any source.
    conn.executescript("pragma journal_mode=off; pragma temp_store=memory; pragma cache_size=-524288;" + SCHEMA)
    writer = IndexBuilder(conn, idx)
    hashes = []
    for i, group in enumerate(shard_groups(idx)):
        data, sha = shard(folder, i, idx, group, timeout)
        hashes.append(sha)
        for sid, h, pairs in data:
            writer.add(sid, h, pairs, master.pop(sid))
        if i % 10 == 0:
            print(i, writer.counts, round(time.monotonic() - start), flush=True)
    projection = folder / "projection.json"
    limit = time.monotonic() + timeout
    while not projection.exists() and time.monotonic() < limit:
        time.sleep(1)
    report = json.loads(projection.read_bytes())
    require(not report["errors"] and report["shards"] == hashes and not master, "Incomplete or stale extraction")
    q = folder / "quality.gz"
    read_aux(q, "catalog", idx["catalog"]["sha256"])
    with gzip.open(q, "rt", encoding="utf-8") as f:
        quality = {sha: (entry, values) for sha, entry, values in map(json.loads, f)}
    writer.finish(quality)
    metadata = dict(schema=1, master=master_sha, source=idx, mapping_fields=MAP_FIELDS,
                    scope="STRUCTURAL_ONLY", projection=digest(projection)[0])
    conn.executemany("insert into metadata values(?,?)", ((k, compact(v)) for k, v in metadata.items()))
    conn.commit()
    conn.executescript(INDEXES)
    conn.close()
    sha, size = digest(tmp)
    os.link(tmp, output)
    tmp.unlink()
    result = dict(sha256=sha, bytes=size, counts=writer.counts, elapsed_s=round(time.monotonic() - start, 3),
                  user_cpu_s=round(time.process_time(), 2), status="BUILT_PENDING_VERIFICATION")
    dump(output.with_suffix(".build.json"), result)
    print(result)


def check_seal(database, receipt, receipt_sha, root):
    """Fast gate before a batch. Does not repeat the byte audit of each coordinate."""
    checked(receipt, receipt_sha)
    result = json.loads(receipt.read_bytes())
    require(result["state"] == "VERIFIED_STRUCTURAL_CANDIDATES", "Unverified manifest")
    checked(database, result["sha256"])
    idx = inputs(root, result["closeout_sha"])
    for name in ("site_index", "pair_index", "catalog"):
        require(idx[name]["sha256"] == result["input_pins"][name], "Different closeout index")
        checked(idx[name]["path"], result["input_pins"][name])
    con = readonly(database)
    try:
        recorded = json.loads(con.execute("select value from metadata where key='source'").fetchone()[0])
        require(recorded == idx, "Candidate set belongs to a different release")
    finally:
        con.close()
    return dict(state="SEALED_INDEX_MATCH", sha256=result["sha256"], copies=idx["copies"])


def lookup(database, sid, pdb, ordinal):
    con = readonly(database)
    con.row_factory = sqlite3.Row
    row = con.execute("select * from candidates where sid=? and apo_pdb=? and qualified_no=?",
                      (sid, pdb, ordinal)).fetchone()
    con.close()
    require(row is not None, "No such qualified copy")
    receipt, _ = read_json(row["receipt"], row["receipt_sha"])
    r = receipt["records"][row["record_no"]]
    require((r["system_id"], r["candidate"], r["apo_observation"]) ==
            (sid, pdb, json.loads(row["observation"])) and
            fingerprint(r["holo_target_members"]) == row["target_evidence_sha"] and
            r["holo_identity"] == json.loads(row["holo_identity"]) and
            mapping_rows(r) == json.loads(row["mapped_site"]) and
            r["apo_assembly"]["qc"]["sha256"] == row["apo_assembly_sha"] and
            r["apo_original"]["sha256"] == row["apo_sha"], "Receipt/observation mismatch")
    return dict(candidate=dict(row), evidence=r)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="action", required=True)
    b = sub.add_parser("build")
    source_args(b)
    b.add_argument("--scratch", type=Path, required=True)
    b.add_argument("--output", type=Path, required=True)
    b.add_argument("--master-sha", required=True)
    b.add_argument("--wait-seconds", type=int, default=0)
    q = sub.add_parser("lookup")
    q.add_argument("database", type=Path)
    q.add_argument("sid")
    q.add_argument("pdb")
    q.add_argument("qualified_no", type=int)
    check = sub.add_parser("check")
    check.add_argument("database", type=Path)
    check.add_argument("--root", type=Path, required=True)
    check.add_argument("--receipt", type=Path, required=True)
    check.add_argument("--receipt-sha", required=True)
    opts = p.parse_args()
    if opts.action == "build":
        build(inputs(opts.root, opts.closeout_sha), opts.scratch, opts.output, opts.master_sha, opts.wait_seconds)
    elif opts.action == "check":
        print(compact(check_seal(opts.database, opts.receipt, opts.receipt_sha, opts.root)))
    else:
        print(compact(lookup(opts.database, opts.sid, opts.pdb, opts.qualified_no)))
