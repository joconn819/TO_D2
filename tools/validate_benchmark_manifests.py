#!/usr/bin/env python3
"""Validate the 16 per-case benchmark manifests against the schema and the frozen suite index."""
import hashlib
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]

try:
    import jsonschema
except ImportError:
    raise SystemExit("jsonschema is required: pip install jsonschema")


def main():
    schema = json.loads((ROOT / "benchmarks/benchmark-manifest.schema.json").read_text())
    suite = json.loads((ROOT / "benchmarks/suite-manifest.json").read_text())
    index = {row["id"]: row for row in suite["cases"]}
    manifest_dir = ROOT / "benchmarks/manifests"
    paths = sorted(manifest_dir.glob("*.json"))
    if len(paths) != 16:
        raise SystemExit(f"expected 16 manifests in {manifest_dir}, found {len(paths)}")
    seen = set()
    for path in paths:
        manifest = json.loads(path.read_text())
        jsonschema.validate(manifest, schema)
        cid = manifest["id"]
        if cid in seen:
            raise SystemExit(f"duplicate manifest id: {cid}")
        seen.add(cid)
        if path.stem != cid:
            raise SystemExit(f"manifest filename {path.name} does not match id {cid}")
        row = index.get(cid)
        if row is None:
            raise SystemExit(f"manifest id not in suite index: {cid}")
        if manifest["provenance"]["case"] != row["case"]:
            raise SystemExit(f"case path mismatch for {cid}")
        if manifest["provenance"]["case_sha256"] != row["case_sha256"]:
            raise SystemExit(f"case hash mismatch for {cid}")
        if hashlib.sha256((ROOT / row["case"]).read_bytes()).hexdigest() != row["case_sha256"]:
            raise SystemExit(f"input changed: {row['case']}")
        if manifest["provenance"]["report"] != row["report"]:
            raise SystemExit(f"report mismatch for {cid}")
        if manifest["provenance"]["comparison"] != row["comparison"]:
            raise SystemExit(f"comparison mismatch for {cid}")
        if manifest["classification_detail"] != row["classification"]:
            raise SystemExit(f"classification detail mismatch for {cid}")
        print(cid, manifest["classification"])
    missing = set(index) - seen
    if missing:
        raise SystemExit(f"missing manifests for: {sorted(missing)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
