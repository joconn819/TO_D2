#!/usr/bin/env python3
"""Compare accepted line-search steps for two 3D bracket traces."""
import argparse
import csv
import json
from pathlib import Path


def read(path):
    with path.open() as stream:
        rows = list(csv.DictReader(stream))
    accepted = {}
    for row in rows:
        if int(row["accepted"]):
            iteration = int(row["iteration"])
            if iteration in accepted:
                raise ValueError("multiple accepted candidates")
            accepted[iteration] = row
    if not accepted or sorted(accepted) != list(range(1, max(accepted)+1)):
        raise ValueError("incomplete accepted steps")
    return accepted


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("serial", type=Path)
    parser.add_argument("cuda", type=Path)
    args = parser.parse_args()
    a, b = read(args.serial), read(args.cuda)
    if a.keys() != b.keys():
        raise ValueError("different iteration counts")
    first = next((i for i in a if a[i]["step"] != b[i]["step"]), None)
    result = {"first_different_accepted_step": first}
    if first is not None:
        result["serial"] = a[first]
        result["cuda"] = b[first]
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
