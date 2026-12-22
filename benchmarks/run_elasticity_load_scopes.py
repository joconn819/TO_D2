#!/usr/bin/env python3
"""Run reproducible 2D load selection, order, weight and failed-bound controls."""
import argparse
from copy import deepcopy
import json
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]


def variants():
    def fixture(key):
        return json.loads((ROOT/f"cases/elasticity-{key}-response-constraints-2d.json").read_text())

    def modify(case, name, limits, count):
        case = deepcopy(case)
        case["name"] = name
        case["optimization"]["iterations"] = count
        for constraint, bound in zip(case["constraints"], limits, strict=True):
            constraint.update(upper_bound=bound, scale=abs(bound))
        return case

    worst, scoped = fixture("worst"), fixture("scoped")
    yield worst, "run"
    yield scoped, "run"
    yield fixture("weighted"), "run"
    active = modify(worst, "active-worst", [-34., 2.1], 1)
    yield active, "first"
    reordered = deepcopy(active)
    reordered["name"] = "reordered-worst"
    reordered["load"]["cases"].reverse()
    reordered["constraints"].reverse()
    yield reordered, "first"
    named = modify(scoped, "active-named", [61., 1.46], 1)
    yield named, "first"
    reweighted = deepcopy(named)
    reweighted["name"] = "reweighted-named"
    for load, weight in zip(reweighted["load"]["cases"], (.95, .05)):
        load["weight"] = weight
    yield reweighted, "first"
    mixed = modify(worst, "mixed-scopes", [-23., 2.4], 1)
    mixed["load"]["aggregation"] = "worst_case"
    mixed["constraints"][0]["load_aggregation"] = "weighted_sum"
    mixed["constraints"][1] = dict(mixed["constraints"][1], load_case="upper")
    del mixed["constraints"][1]["load_aggregation"]
    yield mixed, "first"
    failed = modify(worst, "violated-stress", [-19., 3.], 40)
    failed["optimization"]["filter_radius"] = .25
    yield failed, "violation"
    infeasible = modify(scoped, "infeasible-move", [34., 2.1], 40)
    infeasible["optimization"]["filter_radius"] = .25
    yield infeasible, "reject"


def run(directory, backend, executable, fixtures=variants):
    directory.mkdir(parents=True, exist_ok=True)
    for case, mode in fixtures():
        name = case["name"]
        path = directory/f"{name}.json"
        path.write_text(json.dumps(case, indent=2)+"\n")
        print(name, flush=True)
        completed = subprocess.run(
            ["/usr/bin/time", "-f", "wall_seconds=%e\npeak_rss_kib=%M\nexit=%x",
             "-o", directory/f"{name}.time", sys.executable, ROOT/"tools/topd2.py",
             "run", path, "--backend", backend,
             "--executable", executable, "--output-dir", directory, "--no-realization"],
            text=True, capture_output=True, timeout=180)
        if mode == "reject":
            if not completed.returncode or "infeasible within move bounds" not in completed.stderr:
                raise ValueError(f"unexpected result for {name}: {completed.stderr}")
            (directory/f"{name}.txt").write_text(completed.stderr)
        elif completed.returncode:
            raise ValueError(f"{name}: {completed.stderr}")
        else:
            record = json.loads(completed.stdout)
            if len(record["response_constraints"]) != len(case["constraints"]):
                raise ValueError("missing response reports")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--backend", required=True, choices=("serial", "cuda"))
    parser.add_argument("--executable", type=Path)
    args = parser.parse_args()
    run(args.directory, args.backend, args.executable or
        ROOT/f"build/repo-{args.backend}/projection-bin/topd2")
