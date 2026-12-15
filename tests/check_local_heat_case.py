"""Exercise local heat case execution and replay across a mesh transition."""
import csv
import json
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "realization"))
from density_input import read_vtu_density  # noqa: E402


def main():
    executable = str(Path(sys.argv[1]).resolve())
    case = ROOT / "cases/local-heat-transfer.json"
    command = [sys.executable, str(ROOT / "tools/topd2.py")]
    with tempfile.TemporaryDirectory() as temporary:
        root = Path(temporary)
        checkpoint = root / "checkpoint.json"

        def run(output, *extra):
            subprocess.run(command + ["run", str(case), "--executable", executable,
                                      "--output-dir", str(root / output), *map(str, extra)],
                           check=True, stdout=subprocess.DEVNULL)

        run("full")
        run("partial", "--checkpoint-file", checkpoint, "--stop-after-iteration", 2)
        run("resumed", "--resume-from", checkpoint)
        for suffix in (".csv", ".design.csv", ".optimization.json", ".vtu"):
            name = "local-heat-transfer" + suffix
            assert (root / "full" / name).read_bytes() == (root / "resumed" / name).read_bytes()
        with (root / "full/local-heat-transfer.csv").open() as stream:
            history = list(csv.DictReader(stream))
        assert [row["policy"] for row in history] == [
            "coarse", "coarse", "local", "local", "hp", "hp", "hp"]
        assert all(abs(float(row["volume"]) - .4) < 1e-10 for row in history)
        assert all(float(row["free_residual"]) < 1e-8 for row in history)
        grid = read_vtu_density(root / "full/local-heat-transfer.vtu")
        assert (grid.nx, grid.ny) == (4, 4)
        assert grid.density[1][0] == 1 and grid.density[3][3] == 0
        invalid = json.loads(case.read_text())
        invalid["analysis_refinement"]["schedule"][1]["iteration"] = 0
        invalid_case = root / "invalid.json"
        invalid_case.write_text(json.dumps(invalid))
        result = subprocess.run(command + ["validate", str(invalid_case)], capture_output=True)
        assert result.returncode != 0 and b"refinement schedule" in result.stderr
        bad = json.loads(checkpoint.read_text())
        bad["identity"] = "invalid"
        checkpoint.write_text(json.dumps(bad))
        result = subprocess.run(command + ["run", str(case), "--executable", executable,
                                            "--output-dir", str(root / "bad"),
                                            "--resume-from", str(checkpoint)],
                                capture_output=True)
        assert result.returncode != 0 and b"identity mismatch" in result.stderr


if __name__ == "__main__":
    main()
