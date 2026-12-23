#!/usr/bin/env python3
"""Compare compiled MMA updates on the 2D and 3D conservative stress brackets."""
import argparse
import csv
import math
import json
from pathlib import Path
import shutil
import subprocess
import sys

from l_bracket_optimized_peak_audit import audit

ROOT = Path(__file__).resolve().parents[1]


def run(directory, backend, executable):
    directory.mkdir(parents=True, exist_ok=True)
    for nz, name in [(0, "l-bracket-20x20-conservative-stress"),
                     (2, "l-bracket-20x20x2-conservative-stress-40updates")]:
        out = directory/name
        out.mkdir(exist_ok=True)
        case = ROOT/f"cases/{name}.json"
        data = json.loads(case.read_text())
        if nz and backend == "cuda":
            # The assembled direct solver is Serial-only. Use the same
            # portable state/adjoint path before and after the change.
            data.update(backend="cuda", linear_solver="CGJacobi", operator_representation="matrix_free")
            case = out/"case.json"
        (out/"case.json").write_text(json.dumps(data, indent=2)+"\n")
        subprocess.run(["/usr/bin/time", "-f", "wall_seconds=%e\npeak_rss_kib=%M\nexit=%x",
                        "-o", out/"run.time", "timeout", "300s", sys.executable, ROOT/"tools/topd2.py",
                        "run", case, "--backend", backend, "--executable", executable, "--output-dir", out],
                       stdout=(out/"run.log").open("w"), check=True)
        for suffix in (["density", "history"] if nz else ["density", "history", "cell-centers"]):
            shutil.copyfile(out/f"{name}.{suffix}.csv", out/f"{suffix}.csv")
        report = audit(out, 20, nz)
        (out/"audit.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
        print(name, report["sampled_maximum"], flush=True)


def compare(before, after):
    report = {}
    for name in ("l-bracket-20x20-conservative-stress", "l-bracket-20x20x2-conservative-stress-40updates"):
        a, b = before/name, after/name
        report[name] = {"identical_density_and_history": True}
        for suffix in ("density", "history"):
            paths = [d/f"{name}.{suffix}.csv" for d in (a, b)]
            if paths[0].read_bytes() != paths[1].read_bytes():
                report[name]["identical_density_and_history"] = False
            rows = []
            for path in paths:
                with path.open() as stream:
                    rows.append(list(csv.DictReader(stream)))
            if not rows[0] or rows[0][0].keys() != rows[1][0].keys():
                raise ValueError(f"{name} {suffix} columns changed")
            errors = {}
            for column in rows[0][0]:
                gap = max(abs(float(x[column])-float(y[column]))
                          for x, y in zip(*rows, strict=True))
                if not math.isfinite(gap) or (column in ("iteration", "x", "y", "z", "active_cell_index")
                                             and gap != 0):
                    raise ValueError(f"{name} unmatched {column}")
                errors[column] = gap
            report[name][suffix+"_max_absolute_difference"] = errors
        for key, path in (("before", a), ("after", b)):
            metrics = dict(line.split("=") for line in (path/"run.time").read_text().splitlines())
            if int(metrics["exit"]):
                raise ValueError(f"failed run {path}")
            report[name][key] = dict(wall_seconds=float(metrics["wall_seconds"]),
                                     peak_rss_kib=int(metrics["peak_rss_kib"]))
        check = audit(b, 20, 2 if "20x20x2" in name else 0)
        del check["directory"]
        report[name]["independent_check"] = check
    print(json.dumps(report, indent=2, allow_nan=False))
    if not all(row["identical_density_and_history"] for row in report.values()):
        raise SystemExit("Exact bracket replay failed. See reported differences.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("backend", choices=("serial", "cuda"))
    parser.add_argument("--executable", type=Path)
    parser.add_argument("--compare-before", type=Path)
    args = parser.parse_args()
    if args.compare_before:
        compare(args.compare_before, args.directory)
    else:
        run(args.directory, args.backend, args.executable or
            ROOT/f"build/repo-{args.backend}/projection-bin/topd2")
