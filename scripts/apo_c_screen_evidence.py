"""Bind compressed screening evidence to the exact original JSON bytes."""
import gzip
import hashlib
import json

from apo_c_pilot import publish_bytes, read_json, write_json


def store_screen_evidence(path, evidence, *, compress):
    if not compress:
        write_json(path / "evidence.json", evidence)
        return {}
    payload = (json.dumps(evidence, ensure_ascii=False, indent=2) + "\n").encode("utf8")
    digest = hashlib.sha256(payload).hexdigest()
    stored = gzip.compress(payload, compresslevel=1, mtime=0)
    publish_bytes(path / "evidence.json.gz", stored)
    return {"evidence_storage": {
        "encoding": "gzip", "sha256": digest, "size": len(payload), "stored_size": len(stored),
    }}


def read_screen_evidence(path, decision):
    reference = decision.get("evidence_storage")
    if reference is None:
        return read_json(path / "evidence.json")
    if reference["encoding"] != "gzip":
        raise ValueError("unrecognized screening evidence encoding")
    compressed = path / "evidence.json.gz"
    if compressed.stat().st_size != reference["stored_size"]:
        raise ValueError("stored screening evidence size differs")
    try:
        with gzip.open(compressed, "rb") as stream:
            payload = stream.read(reference["size"] + 1)
    except EOFError as error:
        raise ValueError("screening evidence gzip is incomplete") from error
    if (len(payload) != reference["size"]
            or hashlib.sha256(payload).hexdigest() != reference["sha256"]):
        raise ValueError("screening evidence hash differs")
    return json.loads(payload)
