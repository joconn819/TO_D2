#!/usr/bin/env python3
"""Compare matching Serial and CUDA portable scale histories."""
import argparse
import json
from pathlib import Path
import re


def read(directory):
    record = json.loads((directory/"execution.json").read_text())
    if not record["accepted"]:
        raise ValueError(f"{directory}: run failed")
    rows = re.findall(r"dim=(\d+) iteration=(\d+) compliance=(\S+) residual=(\S+) cg=(\d+)",
                      (directory/"run.log").read_text())
    return record, [(int(d), int(i), float(f), float(r), int(c)) for d, i, f, r, c in rows]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("serial", type=Path)
    parser.add_argument("cuda", type=Path)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    serial, a = read(args.serial)
    cuda, b = read(args.cuda)
    if (serial["backend"] != "serial" or cuda["backend"] != "cuda" or
        any(serial[k] != cuda[k] for k in ("physics", "dimension", "updates")) or
        any(serial.get(k, default) != cuda.get(k, default)
            for k, default in (("stack", "default"), ("export_fields", False))) or
        len(a) != len(b)):
        raise SystemExit("incompatible runs")
    if any(x[:2] != y[:2] for x, y in zip(a, b)):
        raise SystemExit("history indices differ")
    gap = max(abs(x[2]-y[2])/abs(x[2]) for x, y in zip(a, b))
    result = dict(physics=serial["physics"], dimension=serial["dimension"],
                  updates=serial["updates"], maximum_objective_relative_gap=gap,
                  tolerance=1e-4, passed=gap <= 1e-4,
                  serial_cg_iterations=sum(x[4] for x in a),
                  cuda_cg_iterations=sum(x[4] for x in b))
    content = json.dumps(result, indent=2)+"\n"
    if args.output:
        args.output.write_text(content)
    print(content, end="")
    if not result["passed"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
