#!/usr/bin/env python3
"""Measure patch ranking on bounded optimized fields using nested Q1 references."""
import argparse
import csv
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import time

import numpy as np

from patch_indicator_reference import assess

ROOT = Path(__file__).resolve().parents[1]


def run(executable):
    results = {}
    with tempfile.TemporaryDirectory() as temporary:
        root = Path(temporary)
        for physics in ("heat", "elasticity"):
            for dim in (2, 3):
                suffix = "-3d" if dim == 3 else ""
                case = json.loads((ROOT/f"cases/local-{physics}-adaptive-patch{suffix}.json").read_text())
                mesh = case["mesh"]
                n = 8 if dim == 2 else 6
                mesh.update(nx=n, ny=n)
                if dim == 3:
                    mesh["nz"] = n
                shape = (n,)*dim
                mesh["roles"] = [0]*int(np.prod(shape))
                name = case["name"]
                path = root/(name+".json")
                path.write_text(json.dumps(case))
                out = root/name
                start = time.monotonic()
                subprocess.run([sys.executable, str(ROOT/"tools/topd2.py"), "run", str(path),
                                "--executable", str(executable), "--output-dir", str(out)],
                               check=True, stdout=subprocess.DEVNULL)
                elapsed = time.monotonic()-start
                with (out/(name+".design.csv")).open() as stream:
                    design = [float(r["design_value"]) for r in csv.DictReader(stream)]
                material = case["material"]
                request = dict(mesh, **material, design=design,
                               filter_radius=case["optimization"]["filter_radius"], policy="coarse")
                request["source" if physics == "heat" else "vertical_traction"] = case["load"][
                    "source" if physics == "heat" else "vertical_traction"]
                request_path = root/"request.json"
                request_path.write_text(json.dumps(request))
                option = f"--local-{physics}-transfer" + ("-3d" if dim == 3 else "")
                coarse = json.loads(subprocess.check_output(
                    [str(executable), option, str(request_path)], text=True))
                rho = np.array(coarse["physical_density"]).reshape(shape)
                high, low = ((material["conductivity"], material["void_conductivity"])
                             if physics == "heat" else
                             (material["young_modulus"], material["void_modulus"]))
                lengths = [mesh[k] for k in (("width", "height") if dim == 2 else
                                            ("width", "height", "depth"))]
                load = request["source" if physics == "heat" else "vertical_traction"]
                reference = assess(low+(high-low)*rho**3, physics == "elasticity", lengths, load)
                results[f"{physics}_{dim}d"] = dict(design=design, physical_density=rho.ravel().tolist(),
                    elapsed_seconds=elapsed, updates=case["optimization"]["iterations"], reference=reference)
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--executable", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(run(args.executable.resolve()), indent=2, allow_nan=False)+"\n")
