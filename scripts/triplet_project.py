"""Project only explicitly qualified copies from frozen APHCP pair receipts."""
import argparse
import hashlib
import json
import os
import time
import zlib
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

from triplet_sources import checked, digest, dump, inputs, readonly, require, source_args


def compact(obj):
    return json.dumps(obj, ensure_ascii=False, separators=(",", ":"), sort_keys=True)


def fingerprint(obj):
    return hashlib.sha256(compact(obj).encode()).hexdigest()


def read_json(path, sha):
    data = Path(path).read_bytes()
    require(hashlib.sha256(data).hexdigest() == sha, f"Changed receipt or mapping: {path}")
    return json.loads(data), len(data)


def select_records(records, eligible):
    """Return actual zero-based receipt indices in qualified order, never zip the lists."""
    keys = [compact(o) for o in eligible]
    require(len(keys) == len(set(keys)) and keys, "Repeated or empty eligibility")
    wanted = set(keys)
    found = {}
    for i, r in enumerate(records):
        key = compact(r["apo_observation"])
        if key in wanted:
            require(key not in found, "Ambiguous receipt observation")
            found[key] = i
    require(len(found) == len(keys), "Eligible copy missing in receipt")
    return [found[k] for k in keys]


def holo_of(r):
    return {k: r[k] for k in ("holo_identity", "holo_original", "holo_assembly", "holo_system",
                              "holo_source_mapping", "holo_ligand_role", "holo_target_members")}


def mapping_rows(r):
    return [[a.get("holo_instance"), a["holo_label_seq"], a.get("holo_author_seq"),
             a.get("holo_component"), a.get("candidate_instance"), a["candidate_label_seq"],
             a.get("candidate_author_seq", a.get("author_seq")), a.get("candidate_component", a.get("component"))]
            for a in r["mapped_site"]]


def project_site(c, sid, first):
    rows, holo, excluded, nbytes = [], None, 0, 0
    for pdb, sha, n, direct, is_first, blob in c.execute(
            "select pdb,receipt_sha,copies,direct,is_first,evidence from pairs where sid=? order by pdb", (sid,)):
        eligible, strict, deps = json.loads(zlib.decompress(blob))
        require(len(eligible) == n and direct == 0 and not strict, "Unsupported eligibility")
        path = Path(first["receipt"]).with_name(pdb + ".verified.json")
        j, size = read_json(path, sha)
        nbytes += size
        require((j["system_id"], j["pdb"]) == (sid, pdb), "Receipt key")
        selected = select_records(j["records"], eligible)
        excluded += len(j["records"]) - len(selected)
        records, assets, revision = [], set(), None
        for k in selected:
            r = j["records"][k]
            require((r["system_id"], r["candidate"]) == (sid, pdb), "Record key")
            if holo is None:
                holo = holo_of(r)
            require(holo == holo_of(r), "Inconsistent Holo within System")
            src, assembly = r["apo_original"], r["apo_assembly"]
            asset = (src["path"], src["sha256"], assembly["path"], assembly["qc"]["sha256"])
            assets.add(asset)
            require(revision is None or revision == src["revision"], "Mixed revisions")
            revision = src["revision"]
            records.append([k, r["apo_observation"], asset[2], mapping_rows(r),
                            r.get("resolution_A"), r.get("R_free"), r.get("author_annotation")])
        require(assets == set(map(tuple, deps)), f"Dependency mismatch {pdb}")
        require(is_first == (pdb == first["pdb"]), "First pair")
        if is_first:
            require(first["eligible_instances"] == eligible, "First eligibility")
        rows.append([pdb, sha, is_first, revision, deps, records])
    require(holo and rows, "Empty System")
    m = holo["holo_source_mapping"]
    mdata, _ = read_json(m["path"], m["sha256"])
    ho = holo["holo_identity"]
    require((mdata["source_sha256"], mdata["artifact"]["sha256"]) ==
            (ho["source_sha256"], holo["holo_system"]["sha256"]), "Holo artifact pin")
    require(sorted(mdata["partner_member_identities"]) == sorted(ho["target_residue_instances"]),
            "Source target identity")
    require(sorted(mdata["binding_protein_instances"]) == sorted(b[0] for b in ho["binding_instances"]),
            "Source chain identity")
    require((mdata["assembly"], mdata["pdb_id"], mdata["revision"]) ==
            (ho["assembly"], ho["pdb_id"], ho["revision"]) and
            mdata["source_model"] in ho["model_scope"], "Source version/assembly/model")
    return [sid, holo, rows], excluded, nbytes


def project_chunk(path, index, group, pin):
    partial = path.with_suffix(".partial")
    rows, bad, total, excluded, nbytes = [], [], 0, 0, 0
    c = readonly(index)
    for sid, first in group:
        try:
            row, held, size = project_site(c, sid, first)
            rows.append(row)
            total += len(row[2])
            excluded += held
            nbytes += size
        except (ValueError, KeyError, IndexError, TypeError, OSError, zlib.error) as exc:
            bad.append([sid, str(exc)])
    c.close()
    packet = zlib.compress(compact(rows).encode(), 2)
    partial.write_bytes(packet)
    os.replace(partial, path)
    result = dict(sha=hashlib.sha256(packet).hexdigest(), pin=pin, sites=len(rows), errors=bad,
                  pairs=total, excluded=excluded, receipt_bytes=nbytes)
    dump(path.with_suffix(".json"), result)
    return result


def shard_groups(idx, chunk_size=256):
    conn = readonly(idx["site_index"]["path"])
    sites = [(sid, json.loads(fr)) for sid, fr in conn.execute("select sid,first_json from structural")]
    conn.close()
    require(len(sites) == idx["structural_firsts"], "Site count")
    sites.sort(key=lambda s: (s[1]["receipt"], s[0]))
    for i in range(0, len(sites), chunk_size):
        yield sites[i:i + chunk_size]


def shard_pin(idx, group):
    return fingerprint([idx["site_index"], idx["pair_index"], [s[0] for s in group], 1])


def project(idx, folder, workers):
    start = time.monotonic()
    folder.mkdir(exist_ok=True, parents=True)
    for name in ("site_index", "pair_index"):
        checked(idx[name]["path"], idx[name]["sha256"])
    jobs, results = {}, {}
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for i, group in enumerate(shard_groups(idx)):
            path = folder / f"{i:04}.z"
            pin = shard_pin(idx, group)
            if path.is_file() and path.with_suffix(".json").is_file():
                prev = json.loads(path.with_suffix(".json").read_bytes())
                if not prev["errors"] and prev["pin"] == pin and digest(path)[0] == prev["sha"]:
                    results[i] = prev
                    continue
            jobs[pool.submit(project_chunk, path, idx["pair_index"]["path"], group, pin)] = i
        for job in as_completed(jobs):
            item = results[jobs[job]] = job.result()
            if item["errors"]:
                print("check", jobs[job], len(item["errors"]), item["errors"][:2], flush=True)
            if len(results) % 10 == 0:
                print(len(results), sum(q["pairs"] for q in results.values()),
                      round(time.monotonic() - start, 2), flush=True)
    stats = {k: sum(v[k] for v in results.values()) for k in ("pairs", "sites", "excluded", "receipt_bytes")}
    stats.update(shards=[results[k]["sha"] for k in sorted(results)],
                 errors=[e for v in results.values() for e in v["errors"]],
                 elapsed_s=round(time.monotonic() - start, 3))
    dump(folder / "projection.json", stats)
    require(not stats["errors"] and stats["pairs"] == idx["pairs"], "Incomplete projection")
    print({k: v for k, v in stats.items() if k != "shards"})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    source_args(parser)
    parser.add_argument("--scratch", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=8)
    args = parser.parse_args()
    project(inputs(args.root, args.closeout_sha), args.scratch, args.workers)
