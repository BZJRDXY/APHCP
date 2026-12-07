"""Fixed archive chain proposals and bounded candidate ranking for complete Apo sites."""
import argparse
from contextlib import closing
from functools import lru_cache
import hashlib
from pathlib import Path
import re
import sqlite3

import gemmi
from apo_c_pilot import sha


SCHEMA = 1
PROPOSAL_HEAD = 16
EXPLICIT_APO = re.compile(r"(?<![A-Za-z])(?:apo(?:enzyme|protein|form)?|unliganded|ligand[- ]free|unbound)(?![A-Za-z])", re.I)
STANDARD_SEQUENCE = re.compile(r"[ACDEFGHIKLMNPQRSTVWYOU]{40,}")


def sequence_key(value):
    return hashlib.sha256(value.encode("ascii")).digest()


def canonical_sequences(block):
    rows = block.find("_entity_poly.", ["entity_id", "pdbx_seq_one_letter_code_can"])
    collected = {}
    ambiguous = set()
    for entity, raw in rows:
        seq = "".join(gemmi.cif.as_string(raw).split())
        if not STANDARD_SEQUENCE.fullmatch(seq):
            continue
        if entity in collected and collected[entity] != seq:
            ambiguous.add(entity)
        collected[entity] = seq
    return {entity: seq for entity, seq in collected.items() if entity not in ambiguous}


def readonly(path):
    return sqlite3.connect(path.as_uri() + "?mode=ro&immutable=1", uri=True)


@lru_cache(maxsize=8)
def verify_index(path, expected, filesystem_signature):
    if sha(path) != expected:
        raise ValueError("archived chain index SHA-256 differs from its registration")
    with closing(readonly(path)) as db:
        if db.execute("PRAGMA user_version").fetchone()[0] != SCHEMA:
            raise ValueError("unsupported archived chain index schema")
    return path


def checked_index(registration):
    path = Path(registration["path"]).resolve(strict=True)
    stat = path.stat()
    identity = (stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns)
    return verify_index(path, registration["sha256"], identity)


def title_cue(db, pdb):
    row = db.execute("SELECT title FROM pdb_entry WHERE id=?", (pdb,)).fetchone()
    return bool(row and row[0] and EXPLICIT_APO.search(row[0]))


def bounded_title_order(db, order, limit, reserve):
    """Retain the prefix and give up to reserve cutoff-tail candidates a test slot."""
    if not reserve or len(order) <= limit:
        return list(order)
    moved = []
    for pdb in order[limit:]:
        if title_cue(db, pdb):
            moved.append(pdb)
            if len(moved) >= min(reserve, limit):
                break
    split = limit - len(moved)
    return list(order[:split]) + moved + [p for p in order[split:] if p not in moved]


def archive_candidates(registration, catalog, block, chains, holo_pdb):
    """Propose fixed-archive entries for every required side without proving identity."""
    canonical = canonical_sequences(block)
    proposals = []
    path = checked_index(registration)
    with closing(readonly(path)) as index, closing(readonly(Path(catalog))) as titles:
        for chain in chains.values():
            if chain is None:
                return {}, []
            sequences = {canonical.get(chain.entity, ""), "".join(chain.sequence)}
            hits = {}
            for seq in sorted(sequences):
                if STANDARD_SEQUENCE.fullmatch(seq):
                    for pdb, entity in index.execute(
                        "SELECT pdb,entity FROM sequence_chain WHERE sequence_hash=?", (sequence_key(seq),)
                    ):
                        hits.setdefault(pdb, (set(), 2))[0].add(f"{pdb}_{entity}")
            if chain.accession:
                for pdb, entity in index.execute(
                    "SELECT pdb,entity FROM accession_chain WHERE accession=?", (chain.accession,)
                ):
                    hits.setdefault(pdb, (set(), 1))[0].add(f"{pdb}_{entity}")
            hits.pop(holo_pdb, None)
            if not hits:
                return {}, []
            proposals.append(hits)
        if not proposals:
            return {}, []
        common = set.intersection(*(set(hits) for hits in proposals))
        usable = {
            pdb for pdb in common
            if titles.execute(
                "SELECT 1 FROM run_item WHERE pdb_id=? AND stage='FIXED_SOURCE' AND status='PASS' LIMIT 1",
                (pdb,),
            ).fetchone()
        }
        entries = {pdb: sorted(set.union(*(hits[pdb][0] for hits in proposals))) for pdb in usable}
        order = sorted(usable, key=lambda pdb: (
            -sum(hits[pdb][1] for hits in proposals), not title_cue(titles, pdb), pdb
        ))
        return entries, order


def build_index(chains, methods, target):
    """Build once from the project's already frozen public archive metadata."""
    import pyarrow.parquet as parquet

    target = Path(target).resolve()
    temporary = target.with_name(target.name + ".building")
    if target.exists() or temporary.exists():
        raise FileExistsError("choose a new archived chain index path")
    allowed = set()
    for batch in parquet.ParquetFile(methods).iter_batches(columns=["entry_pdb_id", "entry_determination_method"]):
        allowed.update(p.upper() for p, m in zip(*(a.to_pylist() for a in batch.columns), strict=True)
                       if p and m == "X-RAY DIFFRACTION")
    with closing(sqlite3.connect(temporary)) as db, db:
        db.executescript("""
            PRAGMA user_version=1;
            CREATE TABLE sequence_chain (
                sequence_hash BLOB NOT NULL, pdb TEXT NOT NULL, entity TEXT NOT NULL,
                PRIMARY KEY (sequence_hash,pdb,entity)
            ) WITHOUT ROWID;
            CREATE TABLE accession_chain (
                accession TEXT NOT NULL, pdb TEXT NOT NULL, entity TEXT NOT NULL,
                PRIMARY KEY (accession,pdb,entity)
            ) WITHOUT ROWID;
            CREATE TABLE sources (name TEXT PRIMARY KEY, sha256 TEXT NOT NULL);
        """)
        for n, p in (("entry_chains", chains), ("entry_metadata", methods)):
            db.execute("INSERT INTO sources VALUES (?,?)", (n, sha(Path(p))))
        cols = ["entry_pdb_id", "chain_entity_id", "chain_sequence", "chain_uniprot_ids"]
        for batch in parquet.ParquetFile(chains).iter_batches(batch_size=40000, columns=cols):
            by_sequence, by_accession = [], []
            for p, entity, seq, accessions in zip(*(a.to_pylist() for a in batch.columns), strict=True):
                if not p or not entity or p.upper() not in allowed:
                    continue
                p = p.upper()
                if seq and STANDARD_SEQUENCE.fullmatch(seq):
                    by_sequence.append((sequence_key(seq), p, entity))
                by_accession.extend((a, p, entity) for a in accessions or [] if a)
            db.executemany("INSERT OR IGNORE INTO sequence_chain VALUES (?,?,?)", by_sequence)
            db.executemany("INSERT OR IGNORE INTO accession_chain VALUES (?,?,?)", by_accession)
        if db.execute("PRAGMA quick_check").fetchone() != ("ok",):
            raise ValueError("archived chain index failed SQLite integrity check")
    temporary.replace(target)
    return {"path": str(target), "sha256": sha(target)}


if __name__ == "__main__":
    import json

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("chains")
    parser.add_argument("methods")
    parser.add_argument("index")
    args = parser.parse_args()
    print(json.dumps(build_index(args.chains, args.methods, args.index), sort_keys=True))
