#!/usr/bin/env python3
"""Compare portable principal response gradients with an independent Q1 solve."""
import argparse
import json
import math
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
from compare_l_bracket_stress_3d import read_density
from l_bracket_stress_reference import LBracket


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("field", type=Path)
    parser.add_argument("directory", type=Path, help="contains backend field and gradient outputs")
    args = parser.parse_args()
    model = LBracket(20, 2)
    field = read_density(args.field, 20, 2)
    density = np.array([field[tuple(origin)] for origin in model.origins])
    reference, stress, compliance = model.evaluate(density, 2., "maximum_principal")
    result = {}
    for backend in ("serial", "cuda"):
        native = json.loads((args.directory/f"{backend}-field.json").read_text())
        gradients = np.genfromtxt(args.directory/f"{backend}-gradient.csv", delimiter=",", names=True)
        ks = native["ks"] - math.log(native["sample_count"])/2.
        errors = {"ks": abs(ks-reference["ks"])/max(1., abs(reference["ks"])),
                  "compliance": abs(native["compliance"]-reference["compliance"])/abs(reference["compliance"]),
                  "stress_gradient": float(np.linalg.norm(gradients["stress_gradient"]-stress)/np.linalg.norm(stress)),
                  "compliance_gradient": float(np.linalg.norm(gradients["compliance_gradient"]-compliance)/np.linalg.norm(compliance))}
        if not all(math.isfinite(v) and v < 1e-6 for v in errors.values()):
            raise ValueError(f"{backend} fixed field mismatch {errors}")
        result[backend] = errors
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
