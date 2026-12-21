"""Prepare compact independent HoloMaster and original-file metadata for the manifest."""
import argparse
import csv
import gzip
import hashlib
import json
import time
from concurrent.futures import ProcessPoolExecutor
from itertools import islice
from pathlib import Path

from triplet_project import compact
from triplet_sources import checked, digest, dump, inputs, readonly, require, source_args


def master(idx, folder, receipt_sha, output):
    start = time.monotonic()
    receipt = folder / "receipt.json"
    checked(receipt, receipt_sha)
    source = json.loads(receipt.read_bytes())
    require(source["accepted"], "Unaccepted catalog")
    match = source["list_files"]["MATCH"]
    listing = folder / "lists" / match["file"]
    checked(listing, match["sha256"])
    checked(idx["site_index"]["path"], idx["site_index"]["sha256"])
    c = readonly(idx["site_index"]["path"])
    ids = {row[0] for row in c.execute("select sid from structural")}
    c.close()
    selected = {}
    with gzip.open(listing, "rt", encoding="utf-8") as f:
        n = 0
        for row in csv.DictReader(f, delimiter="\t"):
            n += 1
            sid = row["System_ID"]
            if sid in ids:
                require(sid not in selected, "Repeated MATCH id")
                selected[sid] = row
    require(n == idx["sites"] and len(selected) == len(ids), "Incomplete MATCH join")
    db = folder / source["database"]
    checked(db, source["database_sha256"])
    print("master_pins", time.monotonic() - start, flush=True)
    c = readonly(db)
    total = 0
    with gzip.open(output, "xt", encoding="utf-8", compresslevel=2) as out:
        for sid in sorted(ids):
            r = c.execute("""select o.source_status,o.pdb_id,o.revision,o.source_sha256,
                o.system_path,o.evidence_json,d.type_filter,d.label_mask,d.chemical_identity
                from observation o join decision d on d.system_id=o.system_id where o.system_id=?""",
                          (sid,)).fetchone()
            row = selected[sid]
            require(r and (r[0], r[1], r[2], r[6], r[8] or "") ==
                    (row["source_status"], row["PDB"], row["revision"], "MATCH", row["chemical_identity"]),
                    "Master join: " + sid)
            evidence = json.loads(r[5])
            data = [sid, r[0], r[1], r[2], r[3], r[4], r[7], r[8], evidence.get("identity"),
                    evidence.get("files"), evidence.get("qc")]
            out.write(compact(data) + "\n")
            total += 1
            if total % 10000 == 0:
                print(total, round(time.monotonic() - start), flush=True)
    c.close()
    return dict(rows=total, database=source["database_sha256"], match=match["sha256"],
                receipt=receipt_sha, site_index=idx["site_index"]["sha256"])


def qualities(batch):
    import gemmi
    rows = []
    for sha, path in batch:
        raw = Path(path).read_bytes()
        require(hashlib.sha256(raw).hexdigest() == sha, "Changed original " + path)
        if raw[:2] == b"\x1f\x8b":
            raw = gzip.decompress(raw)
        b = gemmi.cif.read_string(raw).sole_block()
        # Preserve every refinement row, including unknown markers, without ranking.
        tags = ("_exptl.method", "_refine.ls_d_res_high", "_refine.ls_R_factor_R_free",
                "_reflns.d_resolution_high", "_em_3d_reconstruction.resolution")
        raw_values = {tag: list(b.find_values(tag)) for tag in tags}
        rows.append([sha, gemmi.cif.as_string(b.find_value("_entry.id")).upper(), raw_values])
    return rows


def quality(idx, workers, output):
    import gemmi
    start = time.monotonic()
    cat = idx["catalog"]
    checked(cat["path"], cat["sha256"])
    c = readonly(cat["path"])
    originals = {}
    for sha, path in c.execute("select sha256,path from files where kind='COORDINATE' order by path"):
        if "/raw/" in path:
            originals.setdefault(sha, path)
    c.close()
    items = iter(originals.items())
    groups = iter(lambda: list(islice(items, 80)), [])
    total = 0
    with ProcessPoolExecutor(max_workers=workers) as pool, gzip.open(
            output, "xt", encoding="utf-8", compresslevel=2) as out:
        for batch in pool.map(qualities, groups):
            for row in batch:
                out.write(compact(row) + "\n")
            total += len(batch)
            if total % 4000 == 0:
                print(total, len(originals), round(time.monotonic() - start), flush=True)
    return dict(rows=total, catalog=cat["sha256"], gemmi=gemmi.__version__)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    source_args(p)
    p.add_argument("--master", type=Path)
    p.add_argument("--master-sha")
    p.add_argument("--workers", type=int, default=4)
    p.add_argument("--output", required=True, type=Path)
    args = p.parse_args()
    begin = time.monotonic()
    index = inputs(args.root, args.closeout_sha)
    summary = (master(index, args.master, args.master_sha, args.output) if args.master
               else quality(index, args.workers, args.output))
    summary.update(elapsed_s=round(time.monotonic() - begin, 3), sha=digest(args.output)[0])
    dump(args.output.with_suffix(".json"), summary)
    print(summary)
