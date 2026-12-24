#!/usr/bin/env python3
"""Locate differing accepted steps in paired 2D bracket traces."""
import argparse
import csv
import json
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    accepted = {}
    for backend in ("serial", "cuda"):
        with (args.directory / f"{backend}.csv").open() as stream:
            rows = list(csv.DictReader(stream))
        accepted[backend] = {int(r["iteration"]): r for r in rows if r["accepted"] == "1"}
    a, b = accepted["serial"], accepted["cuda"]
    if not a or a.keys() != b.keys():
        raise ValueError("accepted iterations differ or are missing")
    first = next((i for i in sorted(a) if a[i]["step"] != b[i]["step"]), None)
    print(json.dumps(dict(first_different_step=first,
                          serial=a.get(first), cuda=b.get(first)), indent=2))


if __name__ == "__main__":
    main()
