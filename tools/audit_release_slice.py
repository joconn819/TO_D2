#!/usr/bin/env python3
"""Check numerical and artifact gates for a recorded clean release slice."""
import argparse
import csv
import json
import math
from pathlib import Path


def number(value):
    n = float(value)
    if not math.isfinite(n):
        raise ValueError("nonfinite numeric result")
    return n


def csv_rows(path):
    with path.open() as stream:
        rows = list(csv.DictReader(stream))
    if not rows:
        raise ValueError(f"empty CSV: {path}")
    return rows


def audit(root, large):
    result = {}
    names = ["mvp", "heat", "elasticity", "sand", "implicit", "figure"]
    if large:
        names += ["large-default", "large-high-cost"]
    for name in names:
        execution = json.loads((root / f"{name}.execution.json").read_text())
        if execution["return_code"] != 0 or execution["timed_out"]:
            raise ValueError(f"{name}: execution failed")
        if name == "figure":
            if not execution.get("figure_matches_archive"):
                raise ValueError("figure differs from archive")
            result[name] = {"matches_archive": True}
            continue
        folder = root / name
        if name == "implicit":
            rows = csv_rows(folder / "optimization-history.csv")
            volume = max(number(r["volume_fraction"]) for r in rows)
            residual = max(number(r["relative_residual"]) for r in rows)
            if volume > 0.401 or residual > 1e-8:
                raise ValueError(f"{name}: volume or residual gate failed")
            result[name] = dict(rows=len(rows), maximum_volume=volume,
                                maximum_residual=residual,
                                initial=number(rows[0]["compliance"]),
                                final=number(rows[-1]["compliance"]))
            continue
        summary_path, = folder.glob("*.optimization.json")
        summary = json.loads(summary_path.read_text())
        history_path = summary_path.with_name(summary_path.name.replace(".optimization.json", ".csv"))
        rows = csv_rows(history_path)
        solve_path = summary_path.with_name(summary_path.name.replace(".optimization.json", ".linear-solves.csv"))
        solves = csv_rows(solve_path)
        volume = max(number(r["volume_fraction"]) for r in rows)
        residual = max(number(r["relative_true_residual"]) for r in solves)
        if volume > 0.401 or residual > 1.1e-8:
            raise ValueError(f"{name}: volume or residual gate failed: {volume}, {residual}")
        initial, final = (number(summary[k]) for k in ("initial_objective", "final_objective"))
        if final > initial * (1 + 1e-8):
            raise ValueError(f"{name}: objective increased")
        result[name] = dict(rows=len(rows), solves=len(solves), maximum_volume=volume,
                            maximum_residual=residual, initial=initial, final=final,
                            stop=summary["stop_reason"])
        if name == "mvp":
            geometry = json.loads(summary_path.with_name(
                summary_path.name.replace(".optimization.json", ".realization.json")).read_text())
            solid = json.loads(summary_path.with_name(
                summary_path.name.replace(".optimization.json", ".reanalysis.json")).read_text())
            validation = geometry["validation"]
            if not all(validation[k] for k in ("watertight", "consistently_oriented", "positive_volume")):
                raise ValueError("MVP solid validation failed")
            if number(solid["relative_free_residual"]) > 1e-8 or number(
                    solid["relative_vertical_force_imbalance"]) > 1e-8:
                raise ValueError("MVP solid equilibrium failed")
            result[name]["solid_compliance"] = number(solid["compliance"])
        if summary.get("formulation") == "SAND":
            diagnostics = summary["sand_diagnostics"]
            if not diagnostics["independent_state_reanalysis"] or number(
                    diagnostics["pde_residual_inf"]) > 1e-8:
                raise ValueError(f"{name}: SAND state check failed")
            result[name]["stationarity"] = number(diagnostics["projected_stationarity"])
            result[name]["kkt_converged"] = diagnostics["kkt_converged"]
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--large", action="store_true")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    content = json.dumps(audit(args.root, args.large), indent=2) + "\n"
    if args.output:
        args.output.write_text(content)
    print(content, end="")


if __name__ == "__main__":
    main()
