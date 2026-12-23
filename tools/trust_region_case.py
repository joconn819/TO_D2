"""Case-runner adapter for the bounded SciPy cantilever reference."""
import csv
import subprocess
from contextlib import contextmanager
import json
from pathlib import Path
import re


def load_pilot(path):
    case = json.loads(Path(path).read_text(encoding="utf-8"))
    physics = case.get("physics")
    if physics not in ("heat", "elasticity"):
        raise ValueError("unsupported pilot physics")
    expected = {"schema_version": 1, "benchmark": physics+"_trust_region_pilot",
                "physics": physics, "dimension": 2, "formulation": "NAND",
                "backend": "serial"}
    if set(case) != set(expected) | {"name", "optimizer", "mesh", "iterations"}:
        raise ValueError("trust-region pilot has unsupported fields")
    if any(case[k] != v for k,v in expected.items()):
        raise ValueError("unsupported trust-region pilot configuration")
    if not isinstance(case["name"], str) or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", case["name"]):
        raise ValueError("invalid trust-region pilot name")
    if case["optimizer"] not in ("SLSQP", "TRUST_CONSTR"):
        raise ValueError("pilot optimizer must be SLSQP or TRUST_CONSTR")
    mesh = case["mesh"]
    if (not isinstance(mesh, dict) or set(mesh) != {"nx", "ny"} or
            type(mesh["nx"]) is not int or type(mesh["ny"]) is not int or
            (mesh["nx"], mesh["ny"]) not in ((8,4), (16,8))):
        raise ValueError("pilot mesh must be 8x4 or 16x8")
    if type(case["iterations"]) is not int or not 1 <= case["iterations"] <= 300:
        raise ValueError("pilot iterations must be in [1, 300]")
    return case


@contextmanager
def native_evaluator(executable, physics, nx):
    if not executable:
        yield None
        return
    import numpy as np
    command = [str(Path(executable).resolve()), "--classical-nand-pilot", physics, "--nx", str(nx)]
    with subprocess.Popen(command, stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True) as child:
        def evaluate(x):
            child.stdin.write(" ".join(format(v, ".17g") for v in x)+"\n")
            child.stdin.flush()
            data = np.asarray(child.stdout.readline().split(), dtype=float)
            if data.size != len(x)+1 or not np.isfinite(data).all():
                raise ValueError("invalid native compliance or gradient")
            return float(data[0]), data[1:]
        try:
            yield evaluate
        finally:
            child.stdin.close()
        if child.wait() != 0:
            raise ValueError("native pilot evaluation failed")


def run_pilot(case, args):
    if args.backend not in (None, "serial"):
        raise ValueError("trust-region pilot supports the serial backend only")
    unsupported = ("density_output", "raw_design_output", "checkpoint_file",
                   "resume_from", "stop_after_iteration", "kkt_failure_snapshot",
                   "kkt_snapshot_qp", "kkt_snapshot_min_iterations", "kkt_snapshot",
                   "gnu_time", "gnu_time_log")
    if (any(getattr(args, key, None) is not None for key in unsupported) or
            args.no_realization or args.design_output != "final" or args.checkpoint_every != 1):
        raise ValueError("trust-region pilot does not support native output or checkpoint options")
    import sys
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "benchmarks"))
    from trust_region_cantilever import qualifies, run
    method = "SLSQP" if case["optimizer"] == "SLSQP" else "trust-constr"
    with native_evaluator(args.executable, case["physics"], case["mesh"]["nx"]) as evaluate:
        row, design, density, history = run(case["mesh"]["nx"], method, case["iterations"],
                                             True, case["physics"], evaluate)
    directory = Path(args.output_dir or "results")
    directory.mkdir(parents=True, exist_ok=True)
    prefix = directory / case["name"]
    Path(str(prefix) + ".resolved.json").write_text(json.dumps(case, indent=2) + "\n")
    row["qualified"] = bool(qualifies(row))
    Path(str(prefix) + ".optimization.json").write_text(json.dumps(row, indent=2) + "\n")
    with Path(str(prefix) + ".csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=["iteration", "compliance", "volume_fraction"], lineterminator="\n")
        writer.writeheader()
        for index, entry in enumerate(history):
            writer.writerow(dict(iteration=index, **entry))
    with Path(str(prefix) + ".design.csv").open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["cell_index", "design", "physical_density"])
        writer.writerows((i, x, rho) for i, (x, rho) in enumerate(zip(design, density.ravel())))
    print(json.dumps(row))
    return 0 if row["qualified"] else 1
