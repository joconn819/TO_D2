#!/usr/bin/env python3
"""Verify that reducing MMA dual evaluations leaves the archived trajectories intact."""
import argparse
import json
from pathlib import Path

import numpy as np

from check_native_ab import variants as ab_variants
from multiload_cantilever_reference import read_density_vtu
from run_elasticity_load_scopes import variants as scope_variants


def timing(prefix):
    seconds = json.loads(prefix.with_suffix(".timing.json").read_text())["seconds"]
    elapsed = dict(line.split("=") for line in prefix.with_suffix(".time").read_text().splitlines())
    if int(elapsed["exit"]):
        raise ValueError(f"nonzero runner status for {prefix}")
    return dict(wall_seconds=float(elapsed["wall_seconds"]),
                optimizer_seconds=seconds["optimizer_update"], rss_kib=int(elapsed["peak_rss_kib"]))


def check(before, after, backend):
    report = {}
    for group, variants in (("ab", ab_variants), ("scopes", scope_variants)):
        for case, mode in variants():
            name = case["name"]
            a, b = before/group/backend/name, after/group/name
            if any(json.loads(prefix.with_suffix(".json").read_text()) != case for prefix in (a, b)):
                raise ValueError(f"fixture mismatch {name}")
            if mode == "reject":
                for prefix in (a, b):
                    if (prefix.with_suffix(".optimization.json").exists() or
                            "infeasible within move bounds" not in prefix.with_suffix(".txt").read_text()):
                        raise ValueError(f"rejection changed {prefix}")
                report[name] = dict(status="same move rejection")
                continue
            for suffix in (".csv", ".response-constraints.csv", ".linear-solves.csv"):
                if a.with_suffix(suffix).read_bytes() != b.with_suffix(suffix).read_bytes():
                    raise ValueError(f"history changed {name}{suffix}")
            old, new = (json.loads(p.with_suffix(".optimization.json").read_text()) for p in (a, b))
            if old != new:
                raise ValueError(f"summary changed {name}")
            fields = [read_density_vtu(p.with_suffix(".vtu"), case) for p in (a, b)]
            if not np.array_equal(*fields):
                raise ValueError(f"density changed {name}")
            report[name] = dict(status="identical histories, summary and field",
                                updates=new["iterations"], before=timing(a), after=timing(b))
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("before", type=Path)
    parser.add_argument("after", type=Path)
    parser.add_argument("backend", choices=("serial", "cuda"))
    args = parser.parse_args()
    print(json.dumps(check(args.before, args.after, args.backend), indent=2, allow_nan=False))
