#!/usr/bin/env python3
"""Audit refinement and coarsening in saved local transfer histories."""
import argparse
import csv
import json
from pathlib import Path


def audit(history, parent_count):
    previous, promoted = set(), set()
    transitions = []
    with history.open() as stream:
        for row in csv.DictReader(stream):
            policy = row["policy"]
            ranked = json.loads(row["selected_parents"])
            if len(ranked) != len(set(ranked)) or any(
                    not isinstance(p, int) or not 0 <= p < parent_count for p in ranked):
                raise ValueError("invalid selected parent index")
            current = set(ranked) if policy in ("adaptive", "adaptive_hp") else set()
            current_p = set(ranked[:(len(ranked) + 1) // 2]) if policy == "adaptive_hp" else set()
            if current != previous or current_p != promoted:
                transitions.append(dict(iteration=int(row["iteration"]),
                                        refined=sorted(current - previous),
                                        coarsened=sorted(previous - current),
                                        promoted=sorted(current_p - promoted),
                                        demoted=sorted(promoted - current_p)))
            previous, promoted = current, current_p
    return transitions


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--history", type=Path, required=True)
    parser.add_argument("--parent-count", type=int, required=True)
    args = parser.parse_args()
    print(json.dumps(audit(args.history, args.parent_count), indent=2))


if __name__ == "__main__":
    main()
