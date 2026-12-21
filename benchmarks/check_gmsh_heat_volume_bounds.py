#!/usr/bin/env python3
"""Check regional volume budgets on the structured Gmsh heat fixture."""
import argparse
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

from heat_l_shaped_ks_reference import read_vtu_cell_density

ROOT = Path(__file__).resolve().parents[1]
# Physical groups in the fixture, ordered from the bottom-left cell.
ROLES = ((0, 1, 2), (2, 0, 1))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--executable", required=True)
    parser.add_argument("--backend", choices=("serial", "cuda"), default="serial")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    report = {}
    names = ("volume-bound-gmsh-heat-2d", "volume-bound-gmsh-heat-refined-2d",
             "volume-bound-gmsh-notched-heat-2d")
    for level, name in enumerate(names):
        with tempfile.TemporaryDirectory() as tmp:
            subprocess.run([sys.executable, str(ROOT / "tools/topd2.py"), "run",
                            str(ROOT / "cases" / (name + ".json")),
                            "--backend", args.backend, "--executable", args.executable,
                            "--output-dir", tmp], check=True, stdout=subprocess.DEVNULL)
            prefix = Path(tmp) / name
            volumes = json.loads(Path(str(prefix) + ".volumes.json").read_text())
            density = read_vtu_cell_density(Path(str(prefix) + ".vtu"))
            if "notched" in name:
                design = math.fsum(value * .05**2 for (x, y), value in density.items()
                                   if x < 8 or y < 8)
                expected = {"design_domain": .64, "design_material": design,
                            "total_domain": .64, "total_material": design,
                            "outside_domain": .36, "keepout": 0.}
                error = max(abs(volumes[key] - value) for key, value in expected.items())
                if error > 2e-6 or len(density) != 400:
                    raise ValueError(f"{name}: notched volume mismatch {error}")
                for bound in volumes["constraints"]:
                    value = design if bound["type"] == "volume" else design / .64
                    if abs(value - bound["value"]) > 2e-6 or bound["residual"] > .001:
                        raise ValueError(f"{name}: bound mismatch {bound}")
                report[name] = {"maximum_error": error, "volumes": volumes}
                continue
            scale = 1 << level
            area = 1 / (scale * scale)
            design = math.fsum(value * area for (x, y), value in density.items()
                               if ROLES[y // scale][x // scale] == 0)
            expected = {"design_domain": 2., "design_material": design, "fixed_solid": 2.,
                        "keepout": 2., "total_domain": 6., "total_material": design + 2.}
            error = max(abs(volumes[key] - value) for key, value in expected.items())
            if error > 2e-6 or len(density) != 6 * scale * scale:
                raise ValueError(f"{name}: volume mismatch {error}")
            for bound in volumes["constraints"]:
                value = (design / 2 if bound["type"] == "volume_fraction" else
                         (design + 2) / 6)
                if abs(value - bound["value"]) > 2e-6 or bound["residual"] > 0.001:
                    raise ValueError(f"{name}: bound mismatch {bound}")
            report[name] = {"maximum_error": error, "volumes": volumes}
    (args.output / "verification.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps({name: row["maximum_error"] for name, row in report.items()}, indent=2))


if __name__ == "__main__":
    main()
