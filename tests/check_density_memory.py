"""Compare saved and in-memory realization for both physics and dimensions."""

import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
from topd2 import _density_grid_from_memory  # noqa: E402
from density_input import read_vtu_density  # noqa: E402
from density_grid_3d import read_vtu_density_3d  # noqa: E402


def main():
    executable = Path(sys.argv[1]).resolve()
    cases = (
        "c3-ramp-mma-80x40-elasticity-2d-convergence-realize",
        "elasticity-cantilever-16x16x32-realization",
        "heat-local-sink-2d-realization",
        "heat-local-sink-3d-realization",
        "mbb-realized-q1-60x20",
        "mbb-full-center-load-refined-60x20",
    )
    with tempfile.TemporaryDirectory() as temporary:
        directory = Path(temporary)
        # Request both transports from the same optimization for a cellwise
        # comparison. The shim removes the marker before forwarding stdout.
        shim = directory / "application"
        shim.write_text(
            f"#!{sys.executable}\n"
            "import os, subprocess, sys\n"
            "args = sys.argv[1:]\n"
            "r = subprocess.run([os.environ['TEST_APPLICATION'], *args, "
            "'--density-memory', 'true'], text=True, stdout=subprocess.PIPE)\n"
            "for line in r.stdout.splitlines():\n"
            "    if line.startswith('TO_D2_DENSITY_JSON '):\n"
            "        open(os.environ['TEST_DENSITY'], 'w').write(line.split(' ', 1)[1])\n"
            "    else:\n"
            "        print(line)\n"
            "sys.exit(r.returncode)\n", encoding="utf-8")
        shim.chmod(0o755)
        for name in cases:
            case = json.loads((ROOT / "cases" / f"{name}.json").read_text())
            mbb = case["benchmark"] in ("mbb_half", "mbb_full")
            if not mbb:
                case["optimization"]["iterations"] = (
                    15 if case["physics"] == "elasticity" else 4)
            if case["physics"] == "elasticity" and not mbb:
                case["realization"]["threshold"] = 0.2
            case_path = directory / f"{name}.json"
            case_path.write_text(json.dumps(case))
            density_path = directory / f"{name}.density.json"
            env = dict(os.environ, TEST_APPLICATION=str(executable),
                       TEST_DENSITY=str(density_path))
            for mode in ("final", "none"):
                output = directory / name / mode
                command = [
                    sys.executable, str(ROOT / "tools/topd2.py"), "run",
                    str(case_path), "--executable",
                    str(shim if mode == "final" else executable),
                    "--output-dir", str(output), "--density-output", mode,
                ]
                run = subprocess.run(command, env=env, text=True, capture_output=True)
                if run.returncode:
                    raise AssertionError(f"{name} {mode}: {run.stderr}\n{run.stdout}")
            from case_config import load_case
            resolved = load_case(case_path)
            memory = _density_grid_from_memory(resolved, json.loads(density_path.read_text()))
            saved_path = directory / name / "final" / f"{name}.vtu"
            saved = (read_vtu_density_3d(saved_path) if case["dimension"] == 3
                     else read_vtu_density(saved_path))
            def values(grid):
                if case["dimension"] == 3:
                    return (v for plane in grid.density for row in plane for v in row)
                return (v for row in grid.density for v in row)
            differences = [(abs(a - b), index, a, b) for index, (a, b) in
                           enumerate(zip(values(memory), values(saved)))]
            # deal.II writes VTU cell data as Float32.
            if max(differences)[0] > 6e-8:
                raise AssertionError(f"{name}: physical density differs {max(differences)}")
            for suffix in ("stl", "realization.json", "reanalysis.json",
                           "mask.bin" if case["dimension"] == 3 else "profile.json"):
                paths = [directory / name / mode / f"{name}.{suffix}"
                         for mode in ("final", "none")]
                if paths[0].read_bytes() != paths[1].read_bytes():
                    raise AssertionError(f"{name}: {suffix} differs")
            if (directory / name / "none" / f"{name}.vtu").exists():
                raise AssertionError(f"{name}: unexpected density VTU")
            print(f"{name}: density and realization parity passed")


if __name__ == "__main__":
    main()
