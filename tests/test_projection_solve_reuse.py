"""Check that projected state solves are repeated only when beta changes."""
import csv
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]


def main():
    executable = Path(sys.argv[1]).resolve()
    environment = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
                       DEAL_II_NUM_THREADS="1", KOKKOS_NUM_THREADS="1")
    with tempfile.TemporaryDirectory() as directory:
        directory = Path(directory)
        for source in ("projection-elasticity-2d.json",
                       "c3-optimizer-oc-elasticity-3d.json",
                       "c3-optimizer-oc-heat-2d.json",
                       "c3-optimizer-oc-heat-3d.json",
                       "mbb-full-center-load-refined-60x20.json"):
            for continuation in (False, True):
                case = json.loads((ROOT / "cases" / source).read_text())
                name = f"reuse-{case['dimension']}d-{source.split('.')[0]}-{continuation}"
                case["name"] = name
                case["mesh"].update(nx=8, ny=4)
                if case["dimension"] == 3:
                    case["mesh"]["nz"] = 4
                case["optimization"].update(
                    iterations=4, change_tolerance=0.0,
                    design_filter="three_field_projected",
                    projection_mode="robust_three_field", projection_beta=1.0,
                    projection_beta_final=3.0 if continuation else 1.0,
                    projection_beta_continuation_iterations=2 if continuation else 0)
                case.setdefault("realization", {})["enabled"] = False
                path = directory / f"{name}.json"
                path.write_text(json.dumps(case))
                subprocess.run([sys.executable, str(ROOT / "tools/topd2.py"), "run",
                                str(path), "--executable", str(executable),
                                "--output-dir", str(directory)], check=True,
                               env=environment, stdout=subprocess.DEVNULL)
                with (directory / f"{name}.linear-solves.csv").open() as stream:
                    rows = list(csv.DictReader(stream))
                state_role = ("state_for_response" if case["physics"] == "heat"
                              else "state_for_compliance")
                phases = [(int(row["optimization_iteration"]), row["phase"])
                          for row in rows if row["solve_role"] == state_role]
                assert [i for i, phase in phases if phase == "pre_update_projected_design"] == (
                    [1, 2] if continuation else []), (name, phases)
                assert [i for i, phase in phases if phase == "updated_design"] == [1, 2, 3, 4], (
                    name, phases)


if __name__ == "__main__":
    main()
