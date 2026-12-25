"""Verify that native scoped constraints respond only to their selected load."""
import csv
import json
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]


def run_case(executable, backend, dimension, stress_factor, displacement_factor):
    name = ("elasticity-compression-transverse-scoped-2d" if dimension == 2
            else "elasticity-scoped-stress-displacement-3d")
    case = json.loads((ROOT / "cases" / (name+".json")).read_text())
    case["optimization"]["iterations"] = 1
    for load in case["load"]["cases"]:
        factor = stress_factor if load["name"] == "compression" else displacement_factor
        if dimension == 2:
            load["traction"]["vector"] = [factor*v for v in load["traction"]["vector"]]
        else:
            load["traction_vector"] = [factor*v for v in load["traction_vector"]]
    with tempfile.TemporaryDirectory() as temporary:
        root = Path(temporary)
        path = root / "case.json"
        path.write_text(json.dumps(case))
        subprocess.run([sys.executable, str(ROOT/"tools/topd2.py"), "run", str(path),
                        "--executable", executable, "--backend", backend,
                        "--output-dir", temporary, "--no-realization"],
                       check=True, stdout=subprocess.DEVNULL)
        with (root/(name+".response-constraints.csv")).open() as stream:
            rows = list(csv.DictReader(stream))
        families = {"displacement_magnitude": "transverse",
                    "ks_maximum_von_mises_stress": "compression"}
        assert all(row["load_case"] == families[row["type"]] for row in rows)
        return {families[row["type"]]: float(row["value"]) for row in rows
                if int(row["iteration"]) == 0}


def main():
    executable = str(Path(sys.argv[1]).resolve())
    for dimension, backend in ((2, "serial"), (3, sys.argv[2])):
        base = run_case(executable, backend, dimension, 1., 1.)
        stress = run_case(executable, backend, dimension, .5, 1.)
        displacement = run_case(executable, backend, dimension, 1., .5)
        def close(a, b):
            return abs(a-b) <= 1e-8*max(1., abs(a), abs(b))
        assert close(stress["transverse"], base["transverse"])
        assert close(displacement["compression"], base["compression"])
        assert close(displacement["transverse"], .5*base["transverse"])
        assert stress["compression"] < base["compression"]


if __name__ == "__main__":
    main()
