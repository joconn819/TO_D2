#!/usr/bin/env python3
"""Run a pairwise screen of the scientific switches in portable Q1 fixtures."""
import argparse
from itertools import combinations, product
import json
import os
from pathlib import Path
import signal
import subprocess
import sys
import tempfile
import time

from check_portable_robust_fields import check
from c3_manifest_coverage import AXES
from run_portable_q1 import digest


def screen_cases():
    axes = tuple(AXES)
    candidates = list(product(*(AXES[a] for a in axes)))
    def pairs(row):
        return {(axes[i], row[i], axes[j], row[j])
                for i, j in combinations(range(len(axes)), 2)}
    coverage = [pairs(row) for row in candidates]
    missing = set().union(*coverage)
    selected = []
    while missing:
        i = max(range(len(candidates)), key=lambda k: len(coverage[k] & missing))
        selected.append(dict(zip(axes, candidates[i])))
        missing -= coverage[i]
    return selected


def flags(row):
    args = ["--jacobi", "--optimizer", row["optimizer"].lower()]
    mapping = row["mapping"]
    if mapping != "identity":
        args += ["--filter-radius", "0.2"]
    if mapping == "one_field_sensitivity":
        args += ["--sensitivity-filter"]
    if mapping.startswith(("single_", "robust_")):
        continued = mapping.endswith("continued")
        args += ["--projection-beta", "1" if continued else "4"]
        if continued:
            args += ["--projection-final", "8", "--projection-steps", "5"]
        if mapping.startswith("robust_"):
            args += ["--robust-offset", "0.1"]
    law, schedule = row["material"].split("_")
    start, final = ((1, 3) if law == "SIMP" else (0, 5))
    if schedule == "fixed":
        start = final
    args += ["--material", law.lower(), "--material-parameter", str(start)]
    if schedule == "continued":
        args += ["--material-final", str(final), "--material-steps", "5"]
    if row["regularization"] != "none":
        args += ["--regularization", row["regularization"].replace("_", "-")]
    return args


def coverage(rows):
    axes = tuple(AXES)
    missing = []
    for a, b in combinations(axes, 2):
        observed = {(r["settings"][a], r["settings"][b]) for r in rows
                    if r["return_code"] == 0}
        missing.extend([a, x, b, y] for x, y in product(AXES[a], AXES[b])
                       if (x, y) not in observed)
    return dict(completed_screens=sum(r["return_code"] == 0 for r in rows),
                missing_scientific_pairs=missing)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--serial-dir", type=Path, required=True)
    p.add_argument("--cuda-dir", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--time-limit", type=int, default=1800)
    a = p.parse_args()
    if not 0 < a.time_limit <= 1800:
        p.error("time limit must be at most 1800 seconds")
    a.output.mkdir(parents=True, exist_ok=False)
    rows = screen_cases()
    deadline = time.monotonic()+a.time_limit
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
               HWLOC_COMPONENTS="-gl")
    runner = Path(__file__).with_name("run_portable_q1.py")
    summary = []
    for index, row in enumerate(rows):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)/"run"
            cmd = [sys.executable, str(runner), "--output", str(root), *flags(row)]
            for backend, directory in (("serial", a.serial_dir), ("cuda", a.cuda_dir)):
                for physics in ("heat", "elasticity"):
                    cmd += [f"--{physics}-{backend}", str((directory/f"portable_{physics}_q1").resolve())]
            remaining = deadline-time.monotonic()
            if remaining <= 0:
                raise SystemExit("screen time budget exhausted")
            proc = subprocess.Popen(cmd, env=env, stdout=subprocess.PIPE,
                                    stderr=subprocess.STDOUT, text=True, start_new_session=True)
            try:
                stdout, _ = proc.communicate(timeout=remaining)
            except subprocess.TimeoutExpired:
                os.killpg(proc.pid, signal.SIGKILL)
                proc.communicate()
                raise SystemExit("screen time budget exhausted")
            record = dict(settings=row, flags=flags(row), return_code=proc.returncode)
            if root.exists():
                for name in ("parity.json", "environment.json"):
                    if (root/name).is_file():
                        record[name.removesuffix(".json")] = json.loads((root/name).read_text())
                record["executions"] = {path.name: json.loads(path.read_text())
                                        for path in sorted(root.glob("*.execution.json"))}
                fields = {}
                for path in sorted(root.glob("*-fields/*.vtu")):
                    entry = dict(sha256=digest(path))
                    if row["mapping"].startswith("robust_"):
                        entry.update(check(path, allow_slack=True))
                    fields[str(path.relative_to(root))] = entry
                record["fields"] = fields
            summary.append(record)
            (a.output/"summary.json").write_text(json.dumps(summary, indent=2)+"\n")
            (a.output/"coverage.json").write_text(json.dumps(coverage(summary), indent=2)+"\n")
            if proc.returncode:
                (a.output/f"screen-{index:03d}-failure.log").write_text(stdout)
                raise SystemExit(f"screen {index} failed")
        print(f"Completed {index+1}/{len(rows)}", flush=True)


if __name__ == "__main__":
    main()
