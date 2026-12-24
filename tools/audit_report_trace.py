#!/usr/bin/env python3
"""Check that the research report's run links match the release inventory."""
import json
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parents[1]


def main():
    inventory = json.loads((ROOT/"benchmarks/release-evidence.json").read_text())
    runs = {run["run_id"]: run for run in inventory["runs"]}
    if len(runs) != len(inventory["runs"]):
        raise SystemExit("duplicate run ID in release inventory")
    report = (ROOT/"benchmarks/research-report.md").read_text()
    section = report.split("## Evidence trace\n", 1)[1].split("\n## ", 1)[0]
    rows = re.findall(r"^\| `([^`]+)` \| \[Archive\]\(([^)]+)\) \|$", section, re.M)
    if not rows or len({run for run, _ in rows}) != len(rows):
        raise SystemExit("missing or duplicate report trace rows")
    for run, link in rows:
        if run not in runs:
            raise SystemExit(f"unknown run ID: {run}")
        target = (ROOT/"benchmarks"/link).resolve()
        expected = (ROOT/runs[run]["artifacts"]).resolve()
        if target != expected or not target.is_dir():
            raise SystemExit(f"incorrect archive link for {run}")
    print(f"{len(rows)} report run links verified")


if __name__ == "__main__":
    main()
