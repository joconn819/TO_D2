"""Compare the 3D multigrid and Jacobi optimization paths."""
import csv
import json
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]


def main():
    executable = str(Path(sys.argv[1]).resolve())
    with tempfile.TemporaryDirectory() as temporary:
        output = Path(temporary)
        histories, solves = {}, {}
        for method in ("mg", "jacobi"):
            name = f"elasticity-3d-{method}-pilot"
            subprocess.run([sys.executable, str(ROOT / "tools/topd2.py"), "run",
                            str(ROOT / "cases" / (name + ".json")),
                            "--executable", executable, "--output-dir", str(output)],
                           check=True, stdout=subprocess.DEVNULL)
            with (output / (name + ".csv")).open() as stream:
                histories[method] = list(csv.DictReader(stream))
            with (output / (name + ".linear-solves.csv")).open() as stream:
                solves[method] = list(csv.DictReader(stream))
        assert len(histories["mg"]) == len(histories["jacobi"]) == 5
        for a, b in zip(histories["mg"], histories["jacobi"]):
            assert abs(float(a["compliance"])-float(b["compliance"])) < 1e-6 * float(b["compliance"])
            assert abs(float(a["volume_fraction"])-float(b["volume_fraction"])) < 1e-10
        for rows in solves.values():
            assert all(float(row["relative_true_residual"]) < 1e-8 for row in rows)
        assert sum(int(row["iterations"]) for row in solves["mg"]) < sum(
            int(row["iterations"]) for row in solves["jacobi"])


if __name__ == "__main__":
    main()
