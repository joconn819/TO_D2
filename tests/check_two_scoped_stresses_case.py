"""Exercise paired stress scopes through the case runner without optional packages."""
import csv
import json
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]


def main():
    executable = str(Path(sys.argv[1]).resolve())
    case = json.loads((ROOT/"cases/elasticity-two-stress-scoped-2d.json").read_text())
    case["optimization"]["iterations"] = 2
    with tempfile.TemporaryDirectory() as temporary:
        root = Path(temporary)
        path = root/"case.json"
        path.write_text(json.dumps(case))
        subprocess.run([sys.executable, str(ROOT/"tools/topd2.py"), "run", str(path),
                        "--executable", executable, "--output-dir", str(root),
                        "--no-realization"], check=True, stdout=subprocess.DEVNULL)
        prefix = root/case["name"]
        summary = json.loads(Path(str(prefix)+".optimization.json").read_text())
        assert [(r["name"], r["objective_selected"]) for r in summary["load_case_responses"]] == [
            ("compression", True), ("transverse", False)]
        assert all("weight" not in r for r in summary["load_case_responses"])
        entries = summary["response_constraints"]
        assert [r["load_case"] for r in entries] == ["compression", "transverse"]
        assert all(r["type"] == "ks_maximum_von_mises_stress" for r in entries)
        with Path(str(prefix)+".response-constraints.csv").open() as stream:
            rows = list(csv.DictReader(stream))
        for entry in entries:
            trace = [r for r in rows if r["load_case"] == entry["load_case"]]
            assert [int(r["iteration"]) for r in trace] == list(range(summary["iterations"]+1))
            for row in trace:
                residual = (float(row["value"])-entry["upper_bound"])/entry["scale"]
                assert abs(residual-float(row["normalized_residual"])) < 1e-12
        assert summary["volume_fraction"] <= case["optimization"]["volume_fraction"]+1e-6


if __name__ == "__main__":
    main()
