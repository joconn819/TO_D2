#!/usr/bin/env python3
"""Validate the 16 frozen benchmark inputs and their report links."""
import hashlib
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
from case_config import load_case


def main():
    manifest = json.loads((ROOT / "benchmarks/suite-manifest.json").read_text())
    cases = manifest["cases"]
    if len(cases) != 16 or len({row["id"] for row in cases}) != 16:
        raise SystemExit("expected 16 distinct benchmark IDs")
    for row in cases:
        path = ROOT / row["case"]
        if hashlib.sha256(path.read_bytes()).hexdigest() != row["case_sha256"]:
            raise SystemExit(f"input changed: {path}")
        if not (ROOT / row["report"]).is_file():
            raise SystemExit(f"missing report: {row['report']}")
        load_case(path)
        print(row["id"], row["classification"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
