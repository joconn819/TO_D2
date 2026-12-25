#!/usr/bin/env python3
"""Compare independently audited spectral screens across backends."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np


def compare(root):
    result = {}
    for name in ("elasticity-two-field-simp-spectral-search-80x40",
                 "heat-two-field-simp-spectral-search-80x80"):
        def design(backend):
            with (root/backend/(name+".design.csv")).open() as stream:
                return np.array([float(r["design_value"]) for r in csv.DictReader(stream)])
        def audit(backend):
            return json.loads((root/backend/(name+".audit.json")).read_text())
        a, b = design("serial"), design("cuda")
        aa, bb = audit("serial"), audit("cuda")
        result[name] = dict(maximum_design_difference=float(np.max(abs(a-b))),
                            rms_design_difference=float(np.mean((a-b)**2)**.5),
                            relative_objective_difference=abs(aa["objective"]-bb["objective"])/abs(aa["objective"]),
                            serial_stationarity=aa["projected_stationarity"],
                            cuda_stationarity=bb["projected_stationarity"])
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    print(json.dumps(compare(parser.parse_args().directory), indent=2))
