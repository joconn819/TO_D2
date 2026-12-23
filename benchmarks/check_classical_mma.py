"""Compare bounded classical pilot exports with native assembled MMA."""
import json
from pathlib import Path
import subprocess
import sys
import numpy as np

from check_heat_case_boundary_flux import reference, read_vtu_density
from check_trust_region_pilot import check, ROOT
from multiload_cantilever_reference import solve_load_case


def compare(folder, physics, nx):
    heat = physics == "heat"
    fixture = "heat-boundary-flux-2d" if heat else "elasticity-domain-regions-2d"
    case = json.loads((ROOT/f"cases/{fixture}.json").read_text())
    name = f"{physics}-mma-{nx}"
    case.update(name=name, optimizer="MMA", linear_solver="SparseDirectUMFPACK",
                operator_representation="assembled", domain_regions=[])
    case["mesh"].update(width=2., nx=nx, ny=nx//2)
    case["optimization"].update(iterations=300, change_tolerance=0., move_limit=.2,
                                design_filter="two_field_density", minimum_density=.001,
                                penalty=3., penalty_final=3.)
    source = folder/f"{name}.json"
    source.write_text(json.dumps(case, indent=2)+"\n")
    subprocess.run([sys.executable, ROOT/"tools/topd2.py", "run", source,
                    "--executable", ROOT/"build/repo-serial/projection-bin/topd2",
                    "--output-dir", folder, "--no-realization"], check=True, timeout=180)
    native = json.loads((folder/f"{name}.optimization.json").read_text())
    density = np.asarray(read_vtu_density(folder/f"{name}.vtu").density)
    independent = (reference.solve(case, density)["thermal_compliance"] if heat else
                   solve_load_case(case, case["load"], density)["compliance"])
    gap = abs(independent-native["final_objective"])/independent
    assert gap < 2e-6 and abs(density.mean()-.4) < 1e-6
    results = dict(mma=native["final_objective"], reassembly_gap=gap)
    for method in ("slsqp", "trust-constr"):
        prefix = folder/f"{physics}-{method}-{nx}"
        check(prefix)
        row = json.loads(prefix.with_suffix(".optimization.json").read_text())
        assert abs(row["initial_compliance"]/native["initial_objective"]-1) < 1e-9
        results[method] = row["final_compliance"]
    return results


if __name__ == "__main__":
    folder = Path(sys.argv[1])
    rows = {f"{p}-{n}": compare(folder, p, n) for p in ("heat", "elasticity") for n in (8, 16)}
    (folder/"comparison.json").write_text(json.dumps(rows, indent=2)+"\n")
