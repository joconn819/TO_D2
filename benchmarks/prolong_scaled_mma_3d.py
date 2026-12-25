#!/usr/bin/env python3
"""Prolong a structured coarse raw design and restore projected volume."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np
from scipy.ndimage import convolve, map_coordinates
from scipy.optimize import brentq

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
from case_config import load_case, structured_design_domain_identity


def transfer(source, source_case, target_case):
    coarse = json.loads(source.read_text())
    if coarse["dimension"] != 3 or coarse["design_order"] != "active_design_cells_ascending_structured_index_zyx":
        raise ValueError("requires a structured 3D design")
    source_model = load_case(source_case)
    identity, count, order = structured_design_domain_identity(source_model, source_case)
    if (coarse["design_domain_identity"] != identity or coarse["design_order"] != order or
            len(coarse["values"]) != count):
        raise ValueError("source design does not match its case")
    case = load_case(target_case)
    mesh, opt = case["mesh"], case["optimization"]
    if any(mesh[k] != source_model["mesh"][k] for k in ("origin", "width", "height", "depth")):
        raise ValueError("source and target domains differ")
    if any(opt[k] != source_model["optimization"][k] for k in (
            "filter_radius", "projection_mode", "projection_threshold",
            "projection_threshold_offset", "projection_beta_final", "ramp_parameter_final")):
        raise ValueError("source and target final mappings differ")
    shape = tuple(mesh[k] for k in ("nz", "ny", "nx"))
    old_shape = tuple(reversed(coarse["effective_subdivisions"]))
    if any(n % m for n, m in zip(shape, old_shape)) or case["domain_regions"]:
        raise ValueError("requires an integer refinement without fixed regions")
    x = np.asarray(coarse["values"]).reshape(old_shape)
    coords = np.meshgrid(*[(np.arange(n)+.5)*m/n-.5
                           for n, m in zip(shape, old_shape)], indexing="ij")
    x = map_coordinates(x, coords, order=1, mode="nearest", prefilter=False)
    spacing = [mesh[k]/n for k, n in zip(("depth", "height", "width"), shape)]
    radius = opt["filter_radius"]
    offsets = np.meshgrid(*[np.arange(-int(np.ceil(radius/h)), int(np.ceil(radius/h))+1)*h
                             for h in spacing], indexing="ij", sparse=True)
    kernel = np.maximum(radius-np.sqrt(sum(t*t for t in offsets)), 0.)
    norm = convolve(np.ones(shape), kernel, mode="constant")
    z = convolve(x, kernel, mode="constant")/norm
    eta = opt["projection_threshold"]-opt["projection_threshold_offset"]
    beta = opt["projection_beta"]
    denominator = np.tanh(beta*eta)+np.tanh(beta*(1-eta))
    def volume(z):
        return float(np.mean((np.tanh(beta*eta)+np.tanh(beta*(z-eta)))/denominator))
    target = opt["volume_fraction"]
    floor = opt["minimum_density"]
    # A convex combination with a constant preserves the filter's normalization.
    endpoint = floor if volume(z) > target else 1.
    alpha = brentq(lambda a: volume((1-a)*z+a*endpoint)-target, 0., 1.)
    x = (1-alpha)*x+alpha*endpoint
    identity, count, order = structured_design_domain_identity(case, target_case)
    if count != x.size:
        raise ValueError("target design count mismatch")
    return dict(schema_version=1, dimension=3, effective_subdivisions=list(reversed(shape)),
                design_order=order, design_domain_identity=identity, values=x.ravel().tolist()), alpha


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("target_case", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--source-case", type=Path, required=True)
    args = parser.parse_args()
    document, fraction = transfer(args.source, args.source_case, args.target_case)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(document, indent=2)+"\n")
    print(f"volume restoration fraction {fraction:.9g}")
