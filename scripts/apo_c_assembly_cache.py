"""Reuse verified physical assembly exports without sharing site-level dispositions."""
import gzip
from hashlib import sha256
from pathlib import Path
import shutil

import gemmi

from apo_c_pilot import read_json, sha
from apo_c_site_run import digest, writer_lock
from apo_c_holo_reference import check_reference_file
from holo_archive_runtime import durable_json


def compress_assembly(source, target):
    with source.open("rb") as plain, target.open("xb") as raw, gzip.GzipFile(
            fileobj=raw, filename="", mode="wb", compresslevel=4, mtime=0) as packed:
        shutil.copyfileobj(plain, packed)
    digest = sha256()
    with gzip.open(target, "rb") as decoded:
        for block in iter(lambda: decoded.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def shared_assembly(directory, source, pdb, assembly, model, structure, exporter, *, compress=False):
    """Bind the derivative to its exact source and exporter code before reuse."""
    export_key = {
        "source": source["sha256"], "revision": source["revision"], "pdb": pdb,
        "assembly": str(assembly), "model": model, "format": "mmcif-gzip-roundtrip-v1" if compress else "mmcif-with-coordinate-roundtrip-v1",
        "exporter": {
            name: sha(Path(__file__).with_name(name))
            for name in ("apo_c_pair.py", "holo_source_mapping.py", "apo_c_assembly_cache.py")
        },
        "gemmi_version": gemmi.__version__,
    }
    key = digest(export_key)
    path = Path(directory) / key[:2] / key
    output = path / ("assembly.cif.gz" if compress else "assembly.cif")
    sidecar = path / "receipt.json"
    with writer_lock(path / "write.lock"):
        if sidecar.is_file():
            receipt = read_json(sidecar)
            if receipt["key"] != export_key:
                raise ValueError("shared assembly record belongs to a different source")
            check_reference_file(output, receipt["qc"]["sha256"])
            return {"path": str(output), "qc": receipt["qc"]}
        pending = path / "assembly.partial.cif"
        pending.unlink(missing_ok=True)
        qc = exporter(structure, assembly, pending)
        if compress:
            packed = path / "assembly.partial.cif.gz"
            packed.unlink(missing_ok=True)
            plain_sha = compress_assembly(pending, packed)
            if plain_sha != qc["sha256"]:
                raise ValueError("compressed Assembly differs after decoding")
            pending.unlink()
            pending = packed
            qc = dict(qc, sha256=sha(packed), bytes=packed.stat().st_size,
                      uncompressed_sha256=plain_sha, uncompressed_bytes=qc["bytes"], encoding="gzip")
        if output.exists():
            check_reference_file(output, qc["sha256"])
            pending.unlink()
        else:
            pending.replace(output)
        durable_json(sidecar, {"key": export_key, "qc": qc})
        return {"path": str(output), "qc": qc}
