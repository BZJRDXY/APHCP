"""Reuse verified physical assembly exports without sharing site-level dispositions."""
from pathlib import Path

import gemmi

from apo_c_pilot import read_json, sha
from apo_c_site_run import digest, writer_lock
from apo_c_holo_reference import check_reference_file
from holo_archive_runtime import durable_json


def shared_assembly(directory, source, pdb, assembly, model, structure, exporter):
    """Bind the derivative to its exact source and exporter code before reuse."""
    export_key = {
        "source": source["sha256"], "revision": source["revision"], "pdb": pdb,
        "assembly": str(assembly), "model": model, "format": "mmcif-with-coordinate-roundtrip-v1",
        "exporter": {
            name: sha(Path(__file__).with_name(name))
            for name in ("apo_c_pair.py", "holo_source_mapping.py", "apo_c_assembly_cache.py")
        },
        "gemmi_version": gemmi.__version__,
    }
    key = digest(export_key)
    path = Path(directory) / key[:2] / key
    output = path / "assembly.cif"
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
        if output.exists():
            check_reference_file(output, qc["sha256"])
            pending.unlink()
        else:
            pending.replace(output)
        durable_json(sidecar, {"key": export_key, "qc": qc})
        return {"path": str(output), "qc": qc}
