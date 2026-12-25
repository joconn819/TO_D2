#!/usr/bin/env python3
"""Check nested energy tolerance and replay across local-transfer physics."""
import csv
import json
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]


def main(executable):
    with tempfile.TemporaryDirectory() as temporary:
        root = Path(temporary)
        case = root/"case.json"
        command = [sys.executable, str(ROOT/"tools/topd2.py")]
        for physics in ("heat", "elasticity"):
            for dim in (2, 3):
                suffix = "-3d" if dim == 3 else ""
                config = json.loads((ROOT/f"cases/local-{physics}-adaptive-patch{suffix}.json").read_text())
                config["optimization"]["iterations"] = 3
                config["analysis_refinement"] = dict(
                    schedule=[dict(iteration=0, policy="adaptive_energy")],
                    relative_energy_tolerance=1e-10)
                case.write_text(json.dumps(config))
                run = command+["run", str(case), "--executable", executable]

                def invoke(folder, *args):
                    subprocess.run(run+["--output-dir", str(root/folder), *map(str, args)],
                                   check=True, stdout=subprocess.DEVNULL, timeout=180)

                invoke("full")
                checkpoint = root/"checkpoint.json"
                invoke("partial", "--checkpoint-file", checkpoint, "--stop-after-iteration", 2)
                invoke("resumed", "--resume-from", checkpoint)
                name = config["name"]
                for extension in (".csv", ".design.csv", ".optimization.json", ".vtu"):
                    filename = name+extension
                    if (root/"full"/filename).read_bytes() != (root/"resumed"/filename).read_bytes():
                        raise ValueError("energy selection replay differs")
                with (root/"full"/(name+".csv")).open() as stream:
                    rows = list(csv.DictReader(stream))
                for row in rows:
                    error = float(row["relative_uniform_energy_error"])
                    reference = float(row["uniform_reference_compliance"])
                    compliance = float(row["compliance"])
                    if (not 0 <= error <= 1e-10 or
                            abs((reference-compliance)/reference-error) > 1e-10 or
                            int(row["energy_trial_count"]) < 1):
                        raise ValueError("energy gate failed")
                config["analysis_refinement"]["relative_energy_tolerance"] = .9
                case.write_text(json.dumps(config))
                invoke("loose", "--stop-after-iteration", 0)
                with (root/"loose"/(name+".csv")).open() as stream:
                    row = next(csv.DictReader(stream))
                selected = json.loads(row["selected_parents"])
                if (not 0 < len(selected) < len(config["mesh"]["roles"]) or
                        int(row["energy_trial_count"]) != 1 or
                        float(row["relative_uniform_energy_error"]) > .9):
                    raise ValueError("loose tolerance did not accept the first patch")
                if physics == "heat" and dim == 2:
                    config["analysis_refinement"]["relative_energy_tolerance"] = .02
                    case.write_text(json.dumps(config))
                    invoke("medium", "--stop-after-iteration", 0)
                    with (root/"medium"/(name+".csv")).open() as stream:
                        row = next(csv.DictReader(stream))
                    if int(row["energy_trial_count"]) < 2 or float(row["relative_uniform_energy_error"]) > .02:
                        raise ValueError("intermediate tolerance did not expand the patch")
                config["analysis_refinement"]["relative_energy_tolerance"] = .9
                config["analysis_refinement"]["relative_gradient_tolerance"] = 1e-10
                case.write_text(json.dumps(config))
                invoke("gradient", "--stop-after-iteration", 0)
                with (root/"gradient"/(name+".csv")).open() as stream:
                    row = next(csv.DictReader(stream))
                if (float(row["relative_uniform_gradient_error"]) > 1e-10 or
                        int(row["energy_trial_count"]) < 2):
                    raise ValueError("gradient tolerance did not expand the patch")
                config["analysis_refinement"]["relative_gradient_tolerance"] = 0
                case.write_text(json.dumps(config))
                if subprocess.run(command+["validate", str(case)], capture_output=True).returncode == 0:
                    raise ValueError("invalid gradient tolerance accepted")
                del config["analysis_refinement"]["relative_gradient_tolerance"]
                config["analysis_refinement"]["relative_energy_tolerance"] = 0
                case.write_text(json.dumps(config))
                if subprocess.run(command+["validate", str(case)], capture_output=True).returncode == 0:
                    raise ValueError("invalid energy tolerance accepted")


if __name__ == "__main__":
    main(str(Path(sys.argv[1]).resolve()))
