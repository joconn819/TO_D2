"""Check independent Gmsh stress and displacement states and adjoint gradients."""
import csv
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"tools"))
from case_config import CaseConfigError, load_case


def main():
    executable, backend = str(Path(sys.argv[1]).resolve()), sys.argv[2]
    with tempfile.TemporaryDirectory() as tmp:
        directory = Path(tmp)
        base = [executable, "--gmsh-elasticity-optimize", str(ROOT/"cases/meshes/l-bracket-20x20.msh"),
                "--clamp-boundary-physical-id", "1", "--load-boundary-physical-id", "2",
                "--vertical-resultant", "-1", "--young-modulus", "1", "--poisson-ratio", ".25",
                "--kinematics", "plane_stress", "--volume-fraction", ".4", "--filter-radius", ".075",
                "--simp-penalty", "3", "--minimum-density", ".001", "--minimum-stiffness-ratio", ".001",
                "--iterations", "0", "--backend", backend, "--ks-stress-parameter", "2",
                "--ks-stress-upper-bound", "1000", "--ks-stress-scale", "1000",
                "--gmsh-secondary-resultant-x", "1", "--gmsh-secondary-resultant-y", "0",
                "--gmsh-displacement-point-x", ".8", "--gmsh-displacement-point-y", ".2",
                "--gmsh-displacement-upper-bound", "1000", "--gmsh-displacement-scale", "1000",
                "--gmsh-displacement-mode", "magnitude", "--export-initial-gradients", "true"]
        def run(extra):
            if len(extra) == 2 and extra[0] in base:
                command = base.copy()
                command[command.index(extra[0])+1] = extra[1]
                return json.loads(subprocess.check_output(command, text=True))
            return json.loads(subprocess.check_output(base+extra, text=True))
        initial = run([])
        n = len(initial["initial_design_displacement_gradient"])
        assert n == 256
        direction = [math.sin(i*.73+.2) for i in range(n)]
        def perturbed(sign):
            path = directory/"design.csv"
            with path.open("w", newline="") as stream:
                writer = csv.writer(stream, lineterminator="\n")
                writer.writerow(("active_design_index", "design_value"))
                writer.writerows((i, .4+sign*1e-5*d) for i, d in enumerate(direction))
            return run(["--initial-design-csv", str(path)])
        plus, minus = perturbed(1), perturbed(-1)
        for response, gradient in (("initial_ks_von_mises_stress", "initial_design_stress_gradient"),
                                   ("initial_displacement", "initial_design_displacement_gradient")):
            fd = (plus[response]-minus[response])/2e-5
            adj = sum(a*b for a, b in zip(initial[gradient], direction, strict=True))
            assert abs(fd-adj) <= 2e-5*max(abs(fd), abs(adj), 1e-8), (response, fd, adj)
        changed = run(["--gmsh-secondary-resultant-x", ".5"])
        assert abs(changed["initial_ks_von_mises_stress"]-initial["initial_ks_von_mises_stress"]) < 1e-9
        assert abs(changed["initial_displacement"]-.5*initial["initial_displacement"]) < 1e-8
        changed = run(["--vertical-resultant", "-.5"])
        assert abs(changed["initial_displacement"]-initial["initial_displacement"]) < 1e-8
        assert changed["initial_ks_von_mises_stress"] < initial["initial_ks_von_mises_stress"]
        horizontal = base.copy()
        horizontal[horizontal.index("--vertical-resultant")+1] = "0"
        horizontal += ["--gmsh-primary-resultant-x", "-1"]
        compressed = json.loads(subprocess.check_output(horizontal, text=True))
        assert abs(compressed["initial_displacement"]-initial["initial_displacement"]) < 1e-8
        assert abs(compressed["initial_ks_von_mises_stress"]-
                   initial["initial_ks_von_mises_stress"]) > 1e-3
        def compression_perturbation(sign):
            path = directory/"compression.csv"
            with path.open("w", newline="") as stream:
                writer = csv.writer(stream, lineterminator="\n")
                writer.writerow(("active_design_index", "design_value"))
                writer.writerows((i, .4+sign*1e-5*d) for i, d in enumerate(direction))
            return json.loads(subprocess.check_output(
                horizontal+["--initial-design-csv", str(path)], text=True))
        plus, minus = compression_perturbation(1), compression_perturbation(-1)
        fd = (plus["initial_ks_von_mises_stress"]-minus["initial_ks_von_mises_stress"])/2e-5
        adj = sum(a*b for a, b in zip(compressed["initial_design_stress_gradient"],
                                       direction, strict=True))
        assert abs(fd-adj) <= 2e-5*max(abs(fd), abs(adj), 1e-8), (fd, adj)
        projection_command = base.copy()
        projection_command[projection_command.index("--gmsh-displacement-mode")+1] = "projection"
        projection_command += ["--gmsh-displacement-direction-x", "0",
                               "--gmsh-displacement-direction-y", "1"]
        projected = json.loads(subprocess.check_output(projection_command, text=True))
        def projected_perturbation(sign):
            path = directory/"projected.csv"
            with path.open("w", newline="") as stream:
                writer = csv.writer(stream, lineterminator="\n")
                writer.writerow(("active_design_index", "design_value"))
                writer.writerows((i, .4+sign*1e-5*d) for i, d in enumerate(direction))
            return json.loads(subprocess.check_output(
                projection_command+["--initial-design-csv", str(path)], text=True))
        plus, minus = projected_perturbation(1), projected_perturbation(-1)
        fd = (plus["initial_displacement"]-minus["initial_displacement"])/2e-5
        adj = sum(a*b for a, b in zip(projected["initial_design_displacement_gradient"],
                                       direction, strict=True))
        assert abs(fd-adj) <= 2e-5*max(abs(fd), abs(adj), 1e-8), (fd, adj)
        # A warm field allows either inequality to affect the first MMA update.
        seed = json.loads((ROOT/"cases/initial-designs/gmsh-scoped-bracket-2d.json").read_text())
        seed_path = directory/"seed.csv"
        with seed_path.open("w", newline="") as stream:
            writer = csv.writer(stream, lineterminator="\n")
            writer.writerow(("active_design_index", "design_value"))
            writer.writerows(enumerate(seed["values"]))
        warm = base.copy()
        for flag, value in (("--iterations", "1"), ("--ks-stress-upper-bound", "32.71891177986164"),
                            ("--ks-stress-scale", "27.26575981655137"),
                            ("--gmsh-displacement-upper-bound", "283.2"),
                            ("--gmsh-displacement-scale", "283.2")):
            warm[warm.index(flag)+1] = value
        warm += ["--initial-design-csv", str(seed_path), "--initial-design-structured-order", "true",
                 "--ks-stress-feasible-line-search", "true", "--move-limit", ".05"]
        def warm_run(flag=None, value=None):
            command = warm.copy()
            if flag:
                command[command.index(flag)+1] = value
            return json.loads(subprocess.check_output(command, text=True))
        limited = warm_run()["final_density_active_cell_order"]
        for flag in ("--gmsh-displacement-upper-bound", "--ks-stress-upper-bound"):
            relaxed = warm_run(flag, "10000")["final_density_active_cell_order"]
            assert max(abs(a-b) for a, b in zip(limited, relaxed, strict=True)) > 1e-6, flag
        case = json.loads((ROOT/"cases/l-bracket-scoped-stress-displacement-2d.json").read_text())
        (directory/"meshes").symlink_to(ROOT/"cases/meshes", target_is_directory=True)
        config_path = directory/"case.json"
        for change in ("same_load", "weighted", "wrong_objective", "zero_load", "duplicate"):
            invalid = json.loads(json.dumps(case))
            if change == "same_load":
                invalid["constraints"][1]["load_case"] = "downward"
            elif change == "weighted":
                invalid["load"]["cases"][1]["weight"] = .5
            elif change == "wrong_objective":
                invalid["load"]["objective_case"] = "transverse"
            elif change == "zero_load":
                invalid["load"]["cases"][1]["resultant"] = [0., 0.]
            else:
                invalid["load"]["cases"][1]["name"] = "downward"
            config_path.write_text(json.dumps(invalid))
            try:
                load_case(config_path)
            except CaseConfigError:
                pass
            else:
                raise AssertionError(f"invalid scoped configuration accepted: {change}")
        subprocess.run([sys.executable, str(ROOT/"tools/topd2.py"), "run",
                        str(ROOT/"cases/l-bracket-scoped-stress-displacement-2d.json"),
                        "--executable", executable, "--backend", backend,
                        "--output-dir", tmp, "--no-realization"], check=True, stdout=subprocess.DEVNULL)
        prefix = directory/case["name"]
        with Path(str(prefix)+".response-constraints.csv").open() as stream:
            rows = list(csv.DictReader(stream))
        assert len(rows) == 2*(case["optimization"]["iterations"]+1)
        assert {(r["type"], r["load_case"]) for r in rows} == {
            ("ks_maximum_von_mises_stress", "downward"), ("displacement_magnitude", "transverse")}
        for row in rows:
            residual = (float(row["value"])-float(row["upper_bound"]))/float(row["scale"])
            assert abs(residual-float(row["normalized_residual"])) < 1e-12
            assert residual <= 1e-6 + 1e-10, row


if __name__ == "__main__":
    main()
