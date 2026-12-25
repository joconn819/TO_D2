#!/usr/bin/env python3
"""Compare two backends' exported two-field OC histories and raw designs."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np


def compare(first, second, name):
    def read(directory, suffix):
        with (directory / (name + suffix)).open() as stream:
            return list(csv.DictReader(stream))
    a, b = read(first, ".design.csv"), read(second, ".design.csv")
    if len(a) != len(b):
        raise ValueError("different design sizes")
    difference = max(abs(float(x["design_value"])-float(y["design_value"])) for x, y in zip(a, b))
    ha, hb = read(first, ".csv"), read(second, ".csv")
    if len(ha) != len(hb):
        raise ValueError("different history lengths")
    key = "compliance" if "compliance" in ha[0] else "objective"
    history_gap = max(abs(float(x[key])-float(y[key]))/max(1., abs(float(x[key])))
                      for x, y in zip(ha, hb))
    if difference > 1e-5 or history_gap > 1e-7:
        raise ValueError(f"backend mismatch {difference}, {history_gap}")
    return dict(max_design_difference=difference, max_normalized_objective_difference=history_gap)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("first", type=Path)
    parser.add_argument("second", type=Path)
    parser.add_argument("name")
    args = parser.parse_args()
    print(json.dumps(compare(args.first, args.second, args.name), indent=2))
