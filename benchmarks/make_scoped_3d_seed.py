#!/usr/bin/env python3
"""Package a native raw design CSV for a matching structured 3D case."""
import argparse
import csv
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"tools"))
from case_config import load_case, structured_design_domain_identity


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", type=Path, required=True)
    parser.add_argument("--design", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    case = load_case(args.case)
    identity, count, order = structured_design_domain_identity(case, args.case)
    with args.design.open() as stream:
        rows = list(csv.DictReader(stream))
    if len(rows) != count or any(int(row["active_design_index"]) != i for i, row in enumerate(rows)):
        raise ValueError("invalid raw design ordering")
    data = dict(schema_version=1, dimension=case["dimension"],
                effective_subdivisions=case["mesh"]["effective_subdivisions"],
                design_order=order, design_domain_identity=identity,
                values=[float(row["design_value"]) for row in rows])
    args.output.write_text(json.dumps(data, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
