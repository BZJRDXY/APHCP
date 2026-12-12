"""Build isolated independent reviewers from fingerprinted historical sources."""
import argparse
import hashlib
import json
from pathlib import Path
import tempfile

SOURCES = {
    "training_fixed_review_v2.py": "a0bc6b5d67185e6cb545910d8bcc6fa93e8dc89e237cbba8c7011a318fc56710",
    "independent_original_coordinates.py": "40156b47afe168baa16e3b22bbcfc28e6921722a7339a3d3608aac72e119bd42",
}


def structure_revision(history):
    """Independent model revision series only. Never borrow a map revision."""
    versions = []
    for row in history:
        if str(row.get("data_content_type")).strip().casefold() != "structure model":
            continue
        parts = [str(row.get(key)) for key in ("major_revision", "minor_revision")]
        if not all(x.isascii() and x.isdecimal() for x in parts):
            return None
        versions.append(tuple(map(int, parts)))
    return ".".join(map(str, max(versions))) if versions else None


def build_reviewers(single, multi, output):
    """Create a private sibling release. Do not edit historical scorer inputs."""
    output = Path(output)
    if output.exists() or output.is_symlink():
        raise FileExistsError(output)
    digest = lambda b: hashlib.sha256(b).hexdigest()
    contents = {"apo_review_revision.py": Path(__file__).read_bytes()}
    before = """    observed = (f'{rr[-1]["major_revision"]}.{rr[-1]["minor_revision"]}' if rr else "")"""
    header = "from __future__ import annotations"
    for name, source in zip(SOURCES, (single, multi), strict=True):
        data = Path(source).read_bytes()
        if digest(data) != SOURCES[name]:
            raise ValueError(f"unrecognized independent reviewer: {name}")
        text = data.decode("utf-8")
        if text.count(before) != 1 or text.count(header) != 1:
            raise ValueError("reviewer patch anchor missing or ambiguous")
        text = text.replace(header, header + "\nfrom apo_review_revision import structure_revision")
        text = text.replace(before, "    observed = structure_revision(rr)")
        # Comparing a string against None cannot accept missing model history.
        compile(text, name, "exec")
        contents[name] = text.encode("utf-8")
    manifest = {"sources": SOURCES, "files": {k: digest(v) for k, v in contents.items()}}
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=output.parent) as tmp:
        stage = Path(tmp) / "review"
        stage.mkdir(mode=0o700)
        for name, data in contents.items():
            (stage / name).write_bytes(data)
            if digest((stage / name).read_bytes()) != manifest["files"][name]:
                raise ValueError("reviewer readback mismatch")
        (stage / "manifest.json").write_text(json.dumps(manifest, sort_keys=True), encoding="utf-8")
        stage.rename(output)
    return manifest


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("single", type=Path)
    parser.add_argument("multi", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    print(json.dumps(build_reviewers(args.single, args.multi, args.output), sort_keys=True))
