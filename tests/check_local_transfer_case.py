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
from density_grid_3d import read_vtu_density_3d  # noqa: E402


def main():
    executable = str(Path(sys.argv[1]).resolve())
    case = (Path(sys.argv[2]).resolve() if len(sys.argv) > 2 else
            ROOT / "cases/local-heat-transfer.json")
    config = json.loads(case.read_text())
    name = config["name"]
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
            artifact = name + suffix
            assert (root / "full" / artifact).read_bytes() == (root / "resumed" / artifact).read_bytes()
        with (root / "full" / (name + ".csv")).open() as stream:
            history = list(csv.DictReader(stream))
        assert [row["policy"] for row in history] == [
            "coarse", "coarse", "local", "local", "hp", "hp", "hp"]
        assert all(abs(float(row["volume"]) - .4) < 1e-10 for row in history)
        assert all(float(row["free_residual"]) < 1e-8 for row in history)
        if "nz" in config["mesh"]:
            grid = read_vtu_density_3d(root / "full" / (name + ".vtu"))
            assert (grid.nx, grid.ny, grid.nz) == tuple(config["mesh"][k] for k in ("nx", "ny", "nz"))
            for index, role in enumerate(config["mesh"]["roles"]):
                if role:
                    assert grid.density[index // (grid.nx*grid.ny)][(index // grid.nx) % grid.ny][index % grid.nx] == (1 if role == 1 else 0)
        else:
            grid = read_vtu_density(root / "full" / (name + ".vtu"))
            assert (grid.nx, grid.ny) == (config["mesh"]["nx"], config["mesh"]["ny"])
            for index, role in enumerate(config["mesh"]["roles"]):
                if role:
                    assert grid.density[index // grid.nx][index % grid.nx] == (1 if role == 1 else 0)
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
