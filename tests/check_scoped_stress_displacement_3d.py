"""Exercise independent 3D stress and displacement scopes through the runner."""
import csv
import json
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]


def main():
    executable = str(Path(sys.argv[1]).resolve())
    case = json.loads((ROOT/"cases/elasticity-scoped-stress-displacement-3d.json").read_text())
    case["optimization"]["iterations"] = 2
    with tempfile.TemporaryDirectory() as temporary:
        root = Path(temporary)
        path = root/"case.json"
        path.write_text(json.dumps(case))
        subprocess.run([sys.executable, str(ROOT/"tools/topd2.py"), "run", str(path),
                        "--executable", executable, "--backend", sys.argv[2], "--output-dir", temporary,
                        "--no-realization"], check=True, stdout=subprocess.DEVNULL)
        prefix = root/case["name"]
        summary = json.loads(Path(str(prefix)+".optimization.json").read_text())
        assert summary["objective_case"] == "compression"
        entries = summary["response_constraints"]
        assert [(r["type"], r["load_case"]) for r in entries] == [
            ("displacement_magnitude", "transverse"),
            ("ks_maximum_von_mises_stress", "compression")]
        assert entries[1]["total_design_sensitivity_available"]
        with Path(str(prefix)+".response-constraints.csv").open() as stream:
            rows = list(csv.DictReader(stream))
        for entry in entries:
            trace = [r for r in rows if r["type"] == entry["type"]]
            assert [int(r["iteration"]) for r in trace] == list(range(summary["iterations"]+1))
            assert all(r["load_case"] == entry["load_case"] for r in trace)
            for row in trace:
                residual = (float(row["value"])-entry["upper_bound"])/entry["scale"]
                assert abs(residual-float(row["normalized_residual"])) < 1e-12


if __name__ == "__main__":
    main()
