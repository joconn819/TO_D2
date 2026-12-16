#!/usr/bin/env python3
"""Compare portable Q1 Serial and CUDA run logs for both physics."""
import argparse
import json
import math
from pathlib import Path
import re

ROW = re.compile(r"dim=(\d+) iteration=(\d+) compliance=(\S+) residual=(\S+) cg=(\d+)")
SUMMARY = re.compile(r"dim=(\d+) max_objective_relative_gap=(\S+) max_gradient_relative_gap=(\S+) max_residual=(\S+)")
REGULARIZED = re.compile(r"dim=(\d+) iteration=(\d+) regularization=(\S+) total_objective=(\S+)")
MATERIAL = re.compile(r"dim=(\d+) iteration=(\d+) material_parameter=(\S+)")
PROJECTION = re.compile(r"dim=(\d+) iteration=(\d+) projection_beta=(\S+)")


def read_log(path):
    rows, summaries, regularized, material, projection = {}, {}, {}, {}, {}
    for line in path.read_text().splitlines():
        if m := ROW.fullmatch(line):
            dim, iteration = map(int, m.group(1, 2))
            objective, residual = map(float, m.group(3, 4))
            if (dim, iteration) in rows or not all(map(math.isfinite, (objective, residual))):
                raise ValueError(f"{path}: duplicate or nonfinite row")
            if objective <= 0 or residual > 1e-10:
                raise ValueError(f"{path}: invalid objective or residual")
            rows[dim, iteration] = objective
        elif m := PROJECTION.fullmatch(line):
            key = tuple(map(int, m.group(1, 2)))
            beta = float(m.group(3))
            if key in projection or not 1. <= beta <= 8.:
                raise ValueError(f"{path}: invalid projection continuation")
            projection[key] = beta
        elif m := MATERIAL.fullmatch(line):
            key = tuple(map(int, m.group(1, 2)))
            parameter = float(m.group(3))
            if key in material or not math.isfinite(parameter) or parameter < 0:
                raise ValueError(f"{path}: invalid material continuation")
            material[key] = parameter
        elif m := REGULARIZED.fullmatch(line):
            key = tuple(map(int, m.group(1, 2)))
            penalty, total = map(float, m.group(3, 4))
            if key in regularized or not all(map(math.isfinite, (penalty, total))) or penalty < 0 or total <= 0:
                raise ValueError(f"{path}: invalid regularized objective")
            regularized[key] = total
        elif m := SUMMARY.fullmatch(line):
            dim = int(m.group(1))
            gaps = list(map(float, m.group(2, 3, 4)))
            if dim in summaries or not all(map(math.isfinite, gaps)) or max(gaps) > 1e-8 or gaps[2] > 1e-10:
                raise ValueError(f"{path}: reference gate failed")
            summaries[dim] = gaps
    if set(rows) != {(d, i) for d in (2, 3) for i in range(6)} or set(summaries) != {2, 3}:
        raise ValueError(f"{path}: incomplete run")
    if regularized and set(regularized) != set(rows):
        raise ValueError(f"{path}: incomplete regularization history")
    if material and set(material) != set(rows):
        raise ValueError(f"{path}: incomplete material history")
    if projection and set(projection) != set(rows):
        raise ValueError(f"{path}: incomplete projection history")
    return rows, summaries, regularized, material, projection


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for physics in ("heat", "elasticity"):
        for backend in ("serial", "cuda"):
            parser.add_argument(f"--{physics}-{backend}", required=True, type=Path)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    result = {}
    for physics in ("heat", "elasticity"):
        serial, ss, sr, sm, sp = read_log(getattr(args, f"{physics}_serial"))
        cuda, cs, cr, cm, cp = read_log(getattr(args, f"{physics}_cuda"))
        if bool(sr) != bool(cr):
            raise ValueError(f"{physics}: regularization mode mismatch")
        if sm != cm:
            raise ValueError(f"{physics}: material continuation mismatch")
        if sp != cp:
            raise ValueError(f"{physics}: projection continuation mismatch")
        by_dim = {}
        for dim in (2, 3):
            gap = max(abs(serial[dim, i]-cuda[dim, i])/serial[dim, i] for i in range(6))
            if gap > 1e-8:
                raise ValueError(f"{physics} {dim}D backend gap {gap}")
            by_dim[str(dim)] = dict(max_backend_objective_relative_gap=gap,
                                    serial_reference=ss[dim], cuda_reference=cs[dim])
            if sr:
                total_gap = max(abs(sr[dim, i]-cr[dim, i])/sr[dim, i] for i in range(6))
                if total_gap > 1e-8:
                    raise ValueError(f"{physics} {dim}D total objective gap {total_gap}")
                by_dim[str(dim)]["max_backend_total_objective_relative_gap"] = total_gap
        result[physics] = by_dim
    content = json.dumps(result, indent=2) + "\n"
    if args.output:
        args.output.write_text(content)
    print(content, end="")


if __name__ == "__main__":
    main()
