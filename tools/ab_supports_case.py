"""Case-runner adapter for the bounded independent-supports Q1 pilot."""
import csv
import json
import math
from pathlib import Path
import re
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "benchmarks"))
from elasticity_ab_supports import Problem, optimize


def load_pilot(path):
    case = json.loads(Path(path).read_text(encoding="utf-8"))
    expected = {"schema_version": 1, "benchmark": "elasticity_ab_supports_pilot",
                "physics": "elasticity", "dimension": 2, "formulation": "NAND",
                "optimizer": "SLSQP", "backend": "serial"}
    if any(case.get(key) != value for key, value in expected.items()):
        raise ValueError("unsupported A/B pilot configuration")
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", case["name"]):
        raise ValueError("invalid A/B pilot name")
    def finite_values(value):
        if isinstance(value, dict):
            return all(finite_values(v) for v in value.values())
        if isinstance(value, list):
            return all(finite_values(v) for v in value)
        return not isinstance(value, (int, float)) or math.isfinite(value)
    if not finite_values(case):
        raise ValueError("A/B pilot numbers must be finite")
    if any(type(case["mesh"][axis]) is not int for axis in ("nx", "ny")):
        raise ValueError("A/B pilot mesh counts must be integers")
    if not 1 <= case["iterations"] <= 200 or type(case["iterations"]) is not int:
        raise ValueError("A/B pilot iterations must be an integer in [1, 200]")
    if any(c["name"] in {"compliance", "volume_fraction"} for c in case["constraints"]):
        raise ValueError("constraint name conflicts with a history column")
    Problem(case)
    return case


def run_pilot(case, args):
    if args.backend not in (None, "serial"):
        raise ValueError("the A/B Q1 pilot supports the serial backend only")
    unsupported = ("executable", "density_output", "raw_design_output", "checkpoint_file", "resume_from",
                   "stop_after_iteration", "kkt_failure_snapshot", "kkt_snapshot_qp",
                   "kkt_snapshot_min_iterations", "kkt_snapshot", "gnu_time", "gnu_time_log")
    if (any(getattr(args, key, None) is not None for key in unsupported) or
            args.no_realization or args.design_output != "final" or args.checkpoint_every != 1):
        raise ValueError("the A/B Q1 pilot does not support native output or checkpoint options")
    directory = Path(args.output_dir or "results")
    directory.mkdir(parents=True, exist_ok=True)
    prefix = directory / case["name"]
    report, history = optimize(case, case["iterations"])
    Path(str(prefix) + ".resolved.json").write_text(
        json.dumps(case, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    Path(str(prefix) + ".optimization.json").write_text(
        json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    with Path(str(prefix) + ".csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=["iteration", *history[0]], lineterminator="\n")
        writer.writeheader()
        for iteration, row in enumerate(history):
            writer.writerow(dict(iteration=iteration, **row))
    print(json.dumps({k: v for k, v in report.items() if k != "design"}, indent=2))
    return 0 if report["success"] else 1
