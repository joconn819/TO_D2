#!/usr/bin/env python3
"""Compare the first ten maximum-principal updates at two CG tolerances."""
import argparse
import csv
import json
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("original", type=Path)
    parser.add_argument("tight", type=Path)
    args = parser.parse_args()

    def history(root, backend):
        with next((root/f"maximum-{backend}").glob("*.history.csv")).open() as stream:
            return list(csv.DictReader(stream))[:11]

    results = {}
    for label, root in (("original", args.original), ("tight", args.tight)):
        a, b = history(root, "serial"), history(root, "cuda")
        if len(a) != 11 or len(b) != 11:
            raise ValueError("expected at least ten updates")
        gaps = [abs(float(x["compliance"])-float(y["compliance"])) /
                abs(float(x["compliance"])) for x,y in zip(a,b)]
        results[label] = {"first_compliance_gap_over_1e_6":
                          next((i for i,gap in enumerate(gaps) if gap > 1e-6), None),
                          "compliance_relative_gaps": gaps}
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()
