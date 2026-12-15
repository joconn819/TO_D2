#!/usr/bin/env python3
"""Rank the saved QP solves in a SAND optimization result."""

import argparse
import json
import sys


def positive_integer(value):
    number = int(value)
    if number <= 0:
        raise argparse.ArgumentTypeError("must be a positive integer")
    return number


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("optimization_json")
    parser.add_argument("--top", type=positive_integer, default=5)
    args = parser.parse_args()
    try:
        with open(args.optimization_json, encoding="utf-8") as source:
            data = json.load(source)
        trace = data.get("sand_diagnostics", {}).get("qp_linear_trace")
        if not isinstance(trace, list) or not trace:
            raise ValueError("missing or empty sand_diagnostics.qp_linear_trace")
        fields = ("iteration", "constraint_rows", "linear_iterations",
                  "regularization_retries", "schur_low_rank_fallbacks",
                  "relative_true_residual", "schur_setup_seconds",
                  "schur_apply_seconds")
        for entry in trace:
            if not isinstance(entry, dict) or any(key not in entry for key in fields):
                raise ValueError("incomplete QP trace entry")
        ranked = sorted(enumerate(trace, 1),
                        key=lambda item: (-item[1]["linear_iterations"], item[0]))
        print("qp sqp rows iterations retries fallbacks true_residual setup_s apply_s")
        for index, entry in ranked[:args.top]:
            values = [str(index)] + [str(entry[key]) for key in fields[:5]]
            values += [f"{entry[key]:.6g}" for key in fields[5:]]
            print(" ".join(values))
    except (OSError, ValueError, TypeError, AttributeError) as error:
        print(f"rank_kkt_qps: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
