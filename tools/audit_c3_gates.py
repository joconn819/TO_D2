#!/usr/bin/env python3
"""Audit existing Stage 2.C.3 evidence without launching scale runs."""
import argparse
import json
from pathlib import Path

from c3_manifest_coverage import summarize

ROOT = Path(__file__).resolve().parents[1]
ARCHIVE = ROOT/"docs/assets/data/c3-convergence-extended-20261216"


def audit():
    coverage = summarize(ROOT/"docs/assets/data")
    grids = {}
    for grid, entry in coverage.items():
        grids[grid] = dict(covered_scientific_pairs=entry["covered_scientific_pairs"],
                           missing_scientific_pairs=entry["missing_scientific_pairs"],
                           observed_solver_paths=sorted(entry["observed"].get("solver", {})))
    runs = {}
    archives = (ARCHIVE, ROOT/"docs/assets/data/c3-convergence-20261215")
    for path in sorted(path for archive in archives for path in archive.glob("*/scale-manifest.json")):
        if path.parent.name not in json.loads((path.parent.parent/"summary.json").read_text())["runs"]:
            continue
        manifest = json.loads(path.read_text())
        m = manifest["measurements"]
        summary = json.loads((path.parent.parent/"summary.json").read_text())["runs"][path.parent.name]
        if not summary.get("last_history_row"):
            continue
        change = float(summary["last_history_row"]["max_design_change"])
        stop = m["stop_reason"]
        if stop == "change_tolerance" and change > .01:
            raise ValueError(f"inconsistent change stop in {path}")
        residuals = [v["maximum"] for v in m["true_linear_residuals"].values()
                     if isinstance(v, dict) and v.get("maximum") is not None]
        if not residuals or max(residuals) > 1e-8 or m["final_volume_fraction"] > .401:
            raise ValueError(f"unqualified residual or volume in {path}")
        runs[path.parent.name] = dict(stop_reason=stop, updates=m["outer_iterations"],
            final_change=change, convergence_qualified=stop == "change_tolerance" and change <= .01,
            peak_host_rss_bytes=m["peak_host_rss_bytes"],
            elapsed_wall_seconds=m["elapsed_wall_seconds"],
            maximum_residual=max(residuals), manifest=str(path.relative_to(ROOT)))
    return dict(scientific_pair_coverage=grids, archived_convergence=runs,
                conclusion="Scientific pairs covered; capped runs and unqualified solver paths remain open.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(audit(), indent=2, sort_keys=True)+"\n")
