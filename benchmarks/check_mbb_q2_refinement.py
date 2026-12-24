#!/usr/bin/env python3
"""Check native and independent optimized Q2 half-MBB responses across meshes."""
import argparse
import json
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pair", nargs=2, action="append", required=True,
                        metavar=("SUMMARY", "REFERENCE"))
    args = parser.parse_args()
    results = []
    for summary_path, reference_path in args.pair:
        summary = json.loads(Path(summary_path).read_text())
        reference = json.loads(Path(reference_path).read_text())
        compliance = summary["final_objective"]
        error = abs(reference["compliance"] - compliance) / abs(compliance)
        if (summary["stop_reason"] != "change_tolerance" or
                abs(summary["volume_fraction"] - 0.5) > 1e-8 or
                abs(reference["density_volume_fraction"] - 0.5) > 1e-6 or
                error > 1e-7 or reference["relative_free_residual"] > 1e-8 or
                reference["relative_vertical_force_imbalance"] > 1e-8):
            raise ValueError(f"Q2 refinement check failed for {summary_path}")
        results.append(dict(nx=reference["nx"], ny=reference["ny"],
                            compliance=compliance, relative_reference_error=error,
                            iterations=summary["iterations"]))
    results.sort(key=lambda result: result["nx"])
    if len({r["nx"] for r in results}) != len(results):
        raise ValueError("duplicate mesh")
    for previous, current in zip(results, results[1:]):
        current["relative_change_from_previous"] = (
            current["compliance"] / previous["compliance"] - 1)
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()
