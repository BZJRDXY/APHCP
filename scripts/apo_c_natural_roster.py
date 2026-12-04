
"""Freeze an ordinary natural Apo cohort from a read-only observation snapshot."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import re
import sqlite3

from apo_c_observed_admission import load_reviews, observed_blockers
from apo_c_pilot import read_json, sha
from holo_archive_runtime import durable_json


HISTORY_PATTERNS = ("sample.json", "samples.json", "case_manifest.json", "reviewed_holo_only.json",
    "runner/natural*.json", "shard-*/samples.json", "actual/samples.json", "approved_run/samples.json",
    "discovery/samples.json", "final/*/samples.json", "batches/*/actual/samples.json")
QC = ("coordinate_identity", "experimental_fidelity", "topology", "partner_scope_qc")


HISTORY_CONTAINERS = ("samples", "sites", "systems", "pdb", "by_site")
SYSTEM_ID = re.compile(r"holo:([A-Za-z0-9]{4}):[A-Za-z0-9_-]+")
PDB_ID = re.compile(r"[A-Za-z0-9]{4}")


def history_records(value):
    """Keep keys from System-indexed maps, including metadata-only values."""
    if isinstance(value, list):
        yield from ((str(n), None, row) for n, row in enumerate(value))
        return
    if isinstance(value, dict):
        if all(SYSTEM_ID.fullmatch(k) for k in value):
            yield from ((key, key, row) for key, row in value.items())
            return
        for name in HISTORY_CONTAINERS:
            if isinstance(value.get(name), (list, dict)):
                yield from history_records(value[name])
                return
    raise ValueError("expected a Holo ID array or a dictionary keyed by full System ID")


def history_identifiers(value):
    pdbs, systems, notes = set(), set(), []
    for where, indexed, raw in history_records(value):
        row = raw.get("case", raw) if isinstance(raw, dict) else raw
        if isinstance(row, dict):
            identity = row.get("holo_identity") or row.get("identity") or {}
            identity_pdb = identity.get("pdb_id") if isinstance(identity, dict) else None
            explicit = row.get("pdb") or row.get("pdb_id") or identity_pdb
            tag = row.get("system_id") or row.get("id")
        else:
            explicit = row if isinstance(row, str) and PDB_ID.fullmatch(row) else None
            tag = row if isinstance(row, str) and SYSTEM_ID.fullmatch(row) else None
        supplied = SYSTEM_ID.fullmatch(tag) if isinstance(tag, str) else None
        site = indexed or (tag if supplied else None)
        inferred = SYSTEM_ID.fullmatch(site).group(1) if site is not None else None
        explicit = explicit.upper() if isinstance(explicit, str) and PDB_ID.fullmatch(explicit) else None
        pdb = inferred.upper() if inferred else explicit
        if (not pdb or (indexed and supplied and tag != indexed) or (explicit and explicit != pdb)):
            notes.append(f"{where}: missing or conflicting Holo System/PDB identifier")
            continue
        pdbs.add(pdb)
        if site is not None:
            systems.add(site)
    return pdbs, systems, notes


def history_pdbs(roots, indices, frozen_history=None):
    explicit = {p.resolve() for p in indices}
    files = explicit.copy()
    frozen_files = {}
    seen = set()
    if frozen_history:
        seen.update(frozen_history["pdb"])
        frozen_files = {Path(name): checksum for name, checksum in frozen_history["files"].items()}
        files.update(frozen_files)
    for root in roots:
        for folder in root.glob("apo-*"):
            if not folder.is_dir() or "private" in folder.name:
                continue
            for pattern in HISTORY_PATTERNS:
                files.update(p for p in folder.glob(pattern) if p.is_file())
    diagnostics, inventory = {}, {}
    for path in sorted(files):
        try:
            fingerprint = sha(path)
            if path in frozen_files and path not in explicit and fingerprint != frozen_files[path]:
                raise ValueError("historical source changed; retained its previously frozen exclusions")
            inventory[str(path)] = fingerprint
            parsed, _, notes = history_identifiers(read_json(path))
            if not parsed:
                notes.append("no usable Holo PDB identifiers")
            if notes:
                raise_or_record = f"{len(notes)} issue(s); " + "; ".join(notes[:4])
                if path in explicit:
                    raise ValueError(raise_or_record)
                diagnostics[str(path)] = raise_or_record
            seen.update(parsed)
        except (OSError, ValueError, TypeError) as error:
            if path in explicit:
                raise ValueError(f"cannot parse explicit history {path}: {error}") from error
            diagnostics[str(path)] = str(error)
    return seen, inventory, diagnostics


def metadata_status(row, status, uri, observed=None):
    if status not in ('REGISTERED','REVIEW','OBSERVED') or not uri:
        return "latest_holo_not_registered"
    if status == 'OBSERVED' and (blockers := observed_blockers(row, observed)):
        return blockers[0]
    identity, kind = row["identity"], row["type"]
    if len(identity["binding_instances"]) != 1:
        return "necessary_receptor_count"
    if len(identity["target_residue_instances"]) != 1 or kind["primary_class"] != "SMALL_MOLECULE":
        return "target_size_or_type"
    if kind.get("whole_partner_unresolved") or kind.get("partial_observation"):
        return "incomplete_partner_metadata"
    if identity["model_scope"] != [1]:
        return "model_scope"
    if row.get('role') not in ('PASS','REVIEW'):
        return 'holo_role_outside_scope'
    if any((row.get("qc") or {}).get(field) != "PASS" for field in QC):
        return "holo_qc_not_pass"
    original = (row.get("files") or {}).get("source_mmcif") or {}
    if not original.get("path"):
        return "fixed_source_locator_missing"
    if original.get("sha256") != identity["source_sha256"]:
        return "fixed_source_fingerprint_conflict"
    return "ordinary_metadata_eligible"


def frame(catalog, past, directory, observed=None):
    db_uri = catalog.as_uri() + "?mode=ro&immutable=1"
    eligible, counts, status_counts = [], Counter(), Counter()
    previous = None
    sql = ("SELECT object_id,pdb_id,status,output_uri,error_message FROM run_item "
           "WHERE object_type='observation' AND stage='STRUCTURE_OBSERVATION' "
           "ORDER BY object_id,updated_at DESC,run_id DESC")
    with sqlite3.connect(db_uri, uri=True) as db, (directory/"mother_table.jsonl").open("x", encoding="utf8") as ledger:
        for sid, pdb, status, uri, body in db.execute(sql):
            status_counts["historical_rows"] += 1
            if previous == sid:
                continue
            previous = sid
            status_counts[status] += 1
            try:
                data = json.loads(body) if body else {}
            except ValueError:
                data = {}
            if not isinstance(data, dict):
                data = {}
            reason = metadata_status(data, status, uri, observed) if {"identity", "type"} <= data.keys() else "metadata_unavailable"
            if status=='OBSERVED' and data.get('system_id') != sid:
                reason='observed_review_identity_mismatch'
            if reason == "ordinary_metadata_eligible" and pdb in past:
                reason = "historical_holo_pdb"
            counts[reason] += 1
            identity = data.get("identity", {})
            ledger.write(json.dumps(dict(system_id=sid,pdb=pdb,status=status,route=reason,
                role=data.get("role"), target_type=data.get("type", {}).get("primary_class"),
                necessary_receptors=len(identity.get("binding_instances", [])),
                target_members=len(identity.get("target_residue_instances", [])),
                revision=identity.get("revision")), sort_keys=True) + "\n")
            if reason != "ordinary_metadata_eligible":
                continue
            original = data["files"]["source_mmcif"]
            eligible.append(dict(id=sid, pdb=pdb, split="natural", holo_status=status,
                qc=data.get("qc"), identity=identity, system_uri=uri, source_uri=original["path"],
                source_record="sealed_observation_source_mmcif"))
    return eligible, counts, status_counts


def verified_base(path, catalog):
    base=read_json(path)
    stat=catalog.stat()
    if (base["catalog"],base["catalog_size_bytes"],base["catalog_mtime_ns"]) != (
            str(catalog),stat.st_size,stat.st_mtime_ns):
        raise ValueError("base mother table belongs to another Holo snapshot")
    for name in ("history.json","mother_table.jsonl"):
        if sha(path.parent/name)!=base["files"][name]:
            raise ValueError(f"base roster artifact changed: {name}")
    return base


def historical_reframe(base_manifest, base, past, root):
    """Reapply only historical exclusion to the immutable pre-outcome mother table."""
    eligible, counts = [], Counter()
    with (base_manifest.parent/"mother_table.jsonl").open(encoding="utf8") as old, (
            root/"mother_table.jsonl").open("x",encoding="utf8") as new:
        for line in old:
            row=json.loads(line)
            route=row["route"]
            if route in {"ordinary_metadata_eligible","historical_holo_pdb"}:
                route="historical_holo_pdb" if row["pdb"] in past else "ordinary_metadata_eligible"
                if route!=row["route"]:
                    row["route"]=route
                    line=json.dumps(row,sort_keys=True)+"\n"
                if route=="ordinary_metadata_eligible":
                    eligible.append({"id":row["system_id"],"pdb":row["pdb"],"revision":row["revision"]})
            counts[route]+=1
            new.write(line)
    if sum(counts.values())!=base["unique_systems"]:
        raise ValueError("historical reframe lost mother-table rows")
    return eligible, counts, base["observed_row_counts"]


def materialize_draw(catalog, draw, observed=None):
    """Bind the selected rows to their exact records in the same sealed registry."""
    sql=("SELECT pdb_id,status,output_uri,error_message FROM run_item "
         "WHERE object_id=? AND object_type='observation' AND stage='STRUCTURE_OBSERVATION' "
         "ORDER BY updated_at DESC,run_id DESC LIMIT 1")
    observed=[]
    with sqlite3.connect(catalog.as_uri()+"?mode=ro&immutable=1",uri=True) as db:
        for candidate in draw:
            sid=candidate["id"]
            pdb,status,uri,body=db.execute(sql,(sid,)).fetchone()
            row=json.loads(body)
            identity=row["identity"]
            if ((pdb,identity["revision"])!=(candidate["pdb"],candidate["revision"])
                    or (status=='OBSERVED' and row.get('system_id')!=sid)
                    or metadata_status(row,status,uri,observed)!="ordinary_metadata_eligible"):
                raise ValueError(f"frozen mother table disagrees with the sealed observation: {sid}")
            observed.append(dict(id=sid,pdb=pdb,split="natural",holo_status=status,qc=row["qc"],
                identity=identity,system_uri=uri,source_uri=row["files"]["source_mmcif"]["path"],
                source_record="sealed_observation_source_mmcif"))
    return observed


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("catalog",type=Path)
    parser.add_argument("output",type=Path)
    parser.add_argument("--history-root",type=Path,action="append",default=[])
    parser.add_argument("--history-index",type=Path,action="append",default=[])
    parser.add_argument("--base-freeze",type=Path,help="reuse the frozen mother table and historical-source cutoff")
    parser.add_argument("--seed",required=True)
    args=parser.parse_args()
    catalog=args.catalog.resolve(strict=True); root=args.output.resolve()
    base=verified_base(args.base_freeze,catalog) if args.base_freeze else None
    if base and (args.seed!=base["seed"] or args.history_root):
        parser.error("a corrected draw keeps the base seed and historical-source cutoff")
    frozen=read_json(args.base_freeze.parent/"history.json") if base else None
    past,history,diagnostics=history_pdbs(args.history_root,args.history_index,frozen)
    root.mkdir(mode=0o700)
    durable_json(root/"history.json",dict(pdb=sorted(past),files=history,diagnostics=diagnostics))
    # This receipt is written before reading even the Holo observation rows.
    durable_json(root/"selection_policy.json",dict(catalog=str(catalog),seed=args.seed,
        history_sha256=sha(root/"history.json"),
        ranking="ascending SHA256(seed|natural-draw|System), then ascending SHA256(seed|dispatch-order|System)",
        metadata_only=True,planned=1000,smoke_prefix=3,
        base_freeze_sha256=sha(args.base_freeze) if base else None))
    observed, receipt_sha = load_reviews()
    reuse_frame = base and base.get('role_policy') == 'observed_review_v2' and base.get('observed_review_sha256')==receipt_sha
    rows, reasons, states=(historical_reframe(args.base_freeze,base,past,root)
                          if reuse_frame else frame(catalog,past,root,observed))
    def order(group, row):
        return hashlib.sha256(f"{args.seed}|{group}|{row['id']}".encode()).hexdigest(),row["id"]
    draw=sorted(sorted(rows,key=lambda row:order("natural-draw",row))[:1000],
                key=lambda row:order("dispatch-order",row))
    if len(draw)!=1000:
        raise ValueError("fewer than 1000 eligible distinct Holo sites")
    if reuse_frame:
        draw=materialize_draw(catalog,draw,observed)
    for i in range(10):
        durable_json(root/f"natural_{i+1:02d}.json",draw[i*100:(i+1)*100])
    durable_json(root/"smoke.json",draw[:3])
    catalog_stat=catalog.stat()
    names=("selection_policy.json","history.json","mother_table.jsonl","smoke.json",
           *(f"natural_{i+1:02d}.json" for i in range(10)))
    summary=dict(catalog=str(catalog),catalog_size_bytes=catalog_stat.st_size,role_policy='observed_review_v2',
        observed_review_sha256=receipt_sha,
        catalog_mtime_ns=catalog_stat.st_mtime_ns,seed=args.seed,
        unique_systems=sum(reasons.values()), metadata_routes=dict(reasons), observed_row_counts=dict(states),
        exclusion_pdbs=len(past), sample_pdbs=len({r["pdb"] for r in draw}), first100_pdbs=len({r["pdb"] for r in draw[:100]}),
        files={name:sha(root/name) for name in names}, candidate_requests=0,
        source_scope="X-ray, model count, covalent links, target atom completeness and actual source SHA are verified before discovery")
    durable_json(root/"freeze.json",summary)
    print(json.dumps(summary,sort_keys=True))


if __name__=="__main__":
    main()

