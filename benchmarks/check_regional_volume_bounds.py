#!/usr/bin/env python3
"""Verify design and total material budgets on generated regional domains."""
import argparse
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np

from heat_l_shaped_ks_reference import read_vtu_cell_density

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "realization"))
from density_grid_3d import read_vtu_density_3d  # noqa: E402


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--executable", required=True)
    parser.add_argument("--backend", choices=("serial", "cuda"), default="serial")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    report = {}
    for name in ("volume-bound-regional-elasticity-2d", "volume-bound-regional-heat-3d"):
        case = json.loads((ROOT / "cases" / (name + ".json")).read_text())
        case["backend"] = args.backend
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "case.json"
            path.write_text(json.dumps(case))
            subprocess.run([sys.executable, str(ROOT / "tools/topd2.py"), "run", str(path),
                            "--executable", args.executable, "--output-dir", tmp],
                           check=True, stdout=subprocess.DEVNULL)
            prefix = Path(tmp) / name
            volumes = json.loads(Path(str(prefix) + ".volumes.json").read_text())
            vtu = Path(str(prefix) + ".vtu")
            axes = ("x", "y", "z")[:case["dimension"]]
            mesh = case["mesh"]
            counts = [mesh["n" + axis] for axis in axes]
            lengths = [mesh[key] for key in ("width", "height", "depth")[:len(axes)]]
            if len(axes) == 2:
                cells = read_vtu_cell_density(vtu)
                density = np.array([[cells[(x, y)] for x in range(counts[0])]
                                    for y in range(counts[1])])
            else:
                density = np.asarray(read_vtu_density_3d(vtu).density)
            role = np.zeros(density.shape, dtype=int)
            grids = np.meshgrid(*[(np.arange(n) + .5) * length / n
                                  for n, length in zip(counts[::-1], lengths[::-1])],
                                indexing="ij")[::-1]
            for region in case["domain_regions"]:
                mask = np.ones(density.shape, dtype=bool)
                for axis, coordinates in zip(axes, grids):
                    lo, hi = region["bounds"][axis]
                    mask &= (coordinates >= lo) & (coordinates < hi)
                role[mask] = {"design": 0, "nondesign_solid": 1,
                              "nondesign_void": 2}[region["role"]]
            cell = math.prod(lengths) / math.prod(counts)
            design_domain = float(np.count_nonzero(role == 0) * cell)
            design_material = float(density[role == 0].sum() * cell)
            fixed = float(np.count_nonzero(role == 1) * cell)
            keepout = float(np.count_nonzero(role == 2) * cell)
            expected = {"design_domain": design_domain, "design_material": design_material,
                        "fixed_solid": fixed, "keepout": keepout,
                        "total_material": design_material + fixed}
            error = max(abs(volumes[key] - value) for key, value in expected.items())
            if (error > 2e-6 or np.max(abs(density[role == 1] - 1)) > 1e-6 or
                    np.max(abs(density[role == 2] - case["optimization"]["minimum_density"])) > 1e-6):
                raise ValueError(f"{name}: regional measure mismatch {error}")
            for bound in volumes["constraints"]:
                value = {"volume": design_material, "volume_fraction": design_material / design_domain,
                         "total_volume": design_material + fixed,
                         "total_volume_fraction": (design_material + fixed) / math.prod(lengths)
                         }[bound["type"]]
                if abs(value - bound["value"]) > 2e-6 or bound["residual"] > 2e-6:
                    raise ValueError(f"{name}: invalid constraint {bound}")
            report[name] = {"maximum_error": error, "volumes": volumes}
    (args.output / "verification.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps({name: data["maximum_error"] for name, data in report.items()}, indent=2))


if __name__ == "__main__":
    main()
