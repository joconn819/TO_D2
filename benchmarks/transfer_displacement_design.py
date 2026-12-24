#!/usr/bin/env python3
"""Transfer a structured 2D cantilever raw design between cell grids."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np
from scipy.ndimage import map_coordinates

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from case_config import load_case, structured_design_domain_identity


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source_case", type=Path)
    parser.add_argument("source_design", type=Path)
    parser.add_argument("target_case", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    source, target = load_case(args.source_case), load_case(args.target_case)
    for case in (source, target):
        if (case["dimension"] != 2 or case["physics"] != "elasticity" or
                case["benchmark"] != "cantilever" or case["domain_regions"] or
                case["mesh"]["type"] != "generated_rectangle"):
            raise ValueError("transfer requires an untagged structured 2D cantilever")
    for key in ("origin", "width", "height"):
        if source["mesh"][key] != target["mesh"][key]:
            raise ValueError("physical domains differ")
    design = json.loads(args.source_design.read_text())
    identity, count, order = structured_design_domain_identity(source, args.source_case)
    if (design["design_domain_identity"] != identity or design["design_order"] != order or
            len(design["values"]) != count):
        raise ValueError("source design identity mismatch")
    sx, sy = source["mesh"]["effective_subdivisions"][:2]
    tx, ty = target["mesh"]["effective_subdivisions"][:2]
    values = np.asarray(design["values"]).reshape(sy, sx)
    y, x = np.meshgrid((np.arange(ty) + .5) * sy / ty - .5,
                       (np.arange(tx) + .5) * sx / tx - .5, indexing="ij")
    transferred = map_coordinates(values, [y, x], order=1, mode="nearest")
    identity, _, order = structured_design_domain_identity(target, args.target_case)
    result = dict(schema_version=1, dimension=2, effective_subdivisions=[tx, ty],
                  design_order=order, design_domain_identity=identity,
                  values=transferred.ravel().tolist())
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
