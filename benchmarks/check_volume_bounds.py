#!/usr/bin/env python3
"""Check volume bounds and reported measures against exported physical densities."""
import argparse
import json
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
    for name, domain in (("volume-bound-elasticity-2d", 2.0),
                         ("volume-bound-heat-3d", 1.0)):
        case = json.loads((ROOT / "cases" / (name + ".json")).read_text())
        case["backend"] = args.backend
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "case.json"
            path.write_text(json.dumps(case))
            result = json.loads(subprocess.check_output([
                sys.executable, str(ROOT / "tools/topd2.py"), "run", str(path),
                "--executable", args.executable, "--output-dir", tmp
            ], text=True))
            prefix = Path(tmp) / name
            volumes = json.loads(Path(str(prefix) + ".volumes.json").read_text())
            vtu = Path(str(prefix) + ".vtu")
            if case["dimension"] == 2:
                density = np.array(list(read_vtu_cell_density(vtu).values()))
            else:
                density = np.asarray(read_vtu_density_3d(vtu).density).ravel()
            fraction = float(density.mean())
            physical = fraction * domain
            error = max(abs(volumes["design_domain"] - domain),
                        abs(volumes["design_material"] - physical),
                        abs(volumes["volume_fraction"] - fraction))
            if error > 1e-6 or len(volumes["constraints"]) != 2:
                raise SystemExit(f"{name}: volume mismatch {volumes}, error {error}")
            for bound in volumes["constraints"]:
                expected = physical if bound["type"] == "volume" else fraction
                if (abs(bound["value"] - expected) > 1e-6 or
                        abs(bound["residual"] - (bound["value"] - bound["upper_bound"])) > 1e-12 or
                        bound["residual"] > 1e-6):
                    raise SystemExit(f"{name}: invalid bound {bound}")
            report[name] = {"density_integral": physical, "maximum_error": error,
                            "iterations": result["iterations"], "volumes": volumes}
    (args.output / "verification.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
