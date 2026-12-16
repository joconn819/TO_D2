#!/usr/bin/env python3
"""Summarize explicit Kokkos deep copies in portable fixture logs."""
import argparse
import json
from pathlib import Path
import re

ROW = re.compile(r"dim=(\d+) transfer_phase=(\w+) h2d_bytes=(\d+) d2h_bytes=(\d+) "
                 r"h2d_calls=(\d+) d2h_calls=(\d+)")
PHASES = {"setup", "iteration", "reference", "output"}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    p.add_argument("--no-iteration-transfers", action="store_true",
                   help="reject explicit host/device copies during CUDA iterations")
    args = p.parse_args()
    result = {}
    for physics in ("heat", "elasticity"):
        for backend in ("serial", "cuda"):
            name = f"{physics}-{backend}"
            rows = {}
            for line in (args.root / f"{name}.log").read_text().splitlines():
                if match := ROW.fullmatch(line):
                    dim, phase = match.groups()[:2]
                    key = (int(dim), phase)
                    if key in rows:
                        raise ValueError(f"duplicate transfer record {name} {key}")
                    rows[key] = dict(zip(("h2d_bytes", "d2h_bytes", "h2d_calls", "d2h_calls"),
                                         map(int, match.groups()[2:])))
            if set(rows) != {(dim, phase) for dim in (2, 3) for phase in PHASES}:
                raise ValueError(f"incomplete transfer records: {name}")
            if backend == "serial" and any(any(row.values()) for row in rows.values()):
                raise ValueError(f"unexpected CUDA transfers: {name}")
            if backend == "cuda" and any(rows[dim, phase]["d2h_bytes"] == 0
                                          for dim in (2, 3) for phase in ("reference", "output")):
                raise ValueError(f"missing expected CUDA reference/output copies: {name}")
            if args.no_iteration_transfers and backend == "cuda" and any(
                    any(rows[dim, "iteration"].values()) for dim in (2, 3)):
                raise ValueError(f"unexpected CUDA iteration copies: {name}")
            result[name] = {str(dim): {phase: rows[dim, phase] for phase in sorted(PHASES)}
                            for dim in (2, 3)}
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
