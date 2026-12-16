#!/usr/bin/env python3
"""Hash or verify the curated release evidence inventory."""
import argparse
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SPEC = ROOT / "benchmarks/release-evidence.json"
MANIFEST = ROOT / "benchmarks/release-evidence-manifest.json"


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024*1024), b""):
            h.update(chunk)
    return h.hexdigest()


def inventory(root, spec):
    files = {}
    for run in spec["runs"]:
        paths = [run["report"], *run["cases"], run["artifacts"]]
        for name in paths:
            path = (root / name).resolve()
            if not path.is_relative_to(root.resolve()) or not path.exists():
                raise ValueError(f"missing or external evidence path: {name}")
            entries = sorted(path.rglob("*")) if path.is_dir() else [path]
            for entry in entries:
                if entry.is_file():
                    if entry.is_symlink():
                        raise ValueError(f"evidence symlink: {entry}")
                    files[entry.relative_to(root).as_posix()] = {
                        "bytes": entry.stat().st_size, "sha256": digest(entry)}
    return {"schema_version": 1, "files": dict(sorted(files.items()))}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true", help="refresh the recorded hashes")
    args = p.parse_args()
    spec = json.loads(SPEC.read_text())
    result = inventory(ROOT, spec)
    result["spec_sha256"] = digest(SPEC)
    if args.write:
        MANIFEST.write_text(json.dumps(result, indent=2, sort_keys=True)+"\n")
    elif result != json.loads(MANIFEST.read_text()):
        raise SystemExit("release evidence differs; inspect changes before refreshing hashes")
    print(f"{len(result['files'])} evidence files")


if __name__ == "__main__":
    main()
