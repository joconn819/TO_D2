"""Exercise partially loaded, missing and merely touching solid boundary faces."""
import json
import math
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
from render_beso_quality_screen import read_density


def check_attachments(executable, folder):
    for method in ("BESO", "ESO", "BESO_CONNECTED"):
        case = json.loads((ROOT/"cases/beso-cantilever-2d.json").read_text())
        case.update(name="attachment-"+method.lower().replace("_", "-"),
                    optimizer=method, linear_solver="SparseDirectUMFPACK")
        case["mesh"].update(nx=10, ny=10)
        case["load"]["patch"].update(center_y=.5, width_y=.21)
        case["optimization"].update(volume_fraction=.4, iterations=32)
        if method == "BESO_CONNECTED":
            case["optimization"].update(beso_initialization="connected_random", volume_fraction=.22)
        source = folder/(case["name"]+".json")
        source.write_text(json.dumps(case))
        subprocess.run([sys.executable, ROOT/"tools/topd2.py", "run", source,
                        "--executable", executable, "--backend", "serial", "--output-dir", folder],
                       check=True)
        mask = read_density(source.with_suffix(".vtu"), 10, 10)
        assert sum(map(sum, mask)) == (22 if method == "BESO_CONNECTED" else 40)
        assert all(row[0] for row in mask)
        assert all(mask[y][-1] for y in range(3, 7))


def main(executable):
    with TemporaryDirectory() as folder:
        source, output = Path(folder)/"solid.json", Path(folder)/"result.json"
        profile = dict(format="TO_D2_PLANAR_PROFILE", coordinate_frame="local_cartesian",
                       dimensions=[2, 1], origin=[1, -2], spacing=[.2, .1],
                       mask=[[1]*10 for _ in range(10)],
                       attachments=[dict(kind="support", side="left", cells=[[0, y] for y in range(10)]),
                                    dict(kind="load", side="right", cells=[[9, y] for y in range(3, 7)])])
        cmd = [executable, "--solid-profile", source, "--solid-output", output,
               "--young-modulus", "1", "--poisson-ratio", "0.3", "--vertical-traction", "-1",
               "--linear-solver", "SparseDirectUMFPACK", "--load-patch-y-center", "0.5",
               "--load-patch-y-width"]
        source.write_text(json.dumps(profile))
        subprocess.run([*cmd, "0.21"], check=True)
        result = json.loads(output.read_text())
        assert math.isclose(result["applied_vertical_force"], -.21, abs_tol=1e-13, rel_tol=0)
        assert result["relative_vertical_force_imbalance"] < 1e-8
        output.unlink()
        touching = subprocess.run([*cmd, "0.20"], capture_output=True, text=True)
        assert touching.returncode and "lie in the load patch" in touching.stderr
        profile["mask"][3][-1] = 0
        profile["attachments"][1]["cells"].pop(0)
        source.write_text(json.dumps(profile))
        missing = subprocess.run([*cmd, "0.21"], capture_output=True, text=True)
        assert missing.returncode and "missing a cell" in missing.stderr
        assert not output.exists()
        check_attachments(executable, Path(folder))


if __name__ == "__main__":
    main(sys.argv[1])
