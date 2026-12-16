#!/usr/bin/env python3
"""Compare serial and CUDA design histories from implicit_heat_nested_nand."""
import argparse
import csv
import json
from pathlib import Path


def rows(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("serial", type=Path)
    parser.add_argument("cuda", type=Path)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    a, b = (rows(path/"optimization-history.csv") for path in (args.serial, args.cuda))
    c, d = (rows(path/"final-active-density.csv") for path in (args.serial, args.cuda))
    if not a or len(a) != len(b) or not c or len(c) != len(d):
        raise SystemExit("history or density lengths differ")
    if any(x["iteration"] != y["iteration"] for x,y in zip(a,b)) or any(
        x["background_cell"] != y["background_cell"] for x,y in zip(c,d)):
        raise SystemExit("iteration or active cell ordering differs")
    gaps = {key: max(abs(float(x[key])-float(y[key])) for x,y in zip(a,b))
            for key in ("compliance", "volume_fraction", "max_design_change")}
    gaps.update({key: max(abs(float(x[key])-float(y[key])) for x,y in zip(c,d))
                 for key in ("design_density", "physical_density", "inside_area")})
    result = dict(history_rows=len(a), active_cells=len(c), maximum_absolute_gaps=gaps,
                  tolerance=1e-8, passed=all(value <= 1e-8 for value in gaps.values()))
    content = json.dumps(result, indent=2)+"\n"
    if args.output:
        args.output.write_text(content)
    print(content, end="")
    return 0 if result["passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
