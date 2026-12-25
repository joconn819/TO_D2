#!/usr/bin/env python3
"""Check two independent stress limits on separate cantilever load cases."""
import argparse
from copy import deepcopy
import csv
import json
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np

from check_native_ab import responses
from check_elasticity_load_scopes import read_density_vtu
from check_elasticity_load_scopes import first_step

ROOT = Path(__file__).resolve().parents[1]
CASE = ROOT/"cases/elasticity-two-stress-scoped-2d.json"


def run(executable, output, backend):
    base = json.loads(CASE.read_text())
    first = deepcopy(base)
    first["name"] = "two-stress-first"
    first["optimization"]["iterations"] = 1
    reversed_case = deepcopy(first)
    reversed_case["name"] = "two-stress-reversed"
    reversed_case["load"]["cases"].reverse()
    reversed_case["constraints"].reverse()
    changed = deepcopy(first)
    changed["name"] = "two-stress-support"
    changed["load"]["cases"][1]["support"] = "top"
    reports, fields = {}, {}
    output.mkdir(parents=True, exist_ok=True)
    for case in (base, first, reversed_case, changed):
        path = output/(case["name"]+".json")
        path.write_text(json.dumps(case, indent=2)+"\n")
        subprocess.run([sys.executable, str(ROOT/"tools/topd2.py"), "run", str(path),
                        "--executable", str(executable), "--backend", backend,
                        "--output-dir", str(output),
                        "--no-realization"], check=True, stdout=subprocess.DEVNULL, timeout=180)
        prefix = output/case["name"]
        summary = json.loads(Path(str(prefix)+".optimization.json").read_text())
        for load in summary["load_case_responses"]:
            if ("weight" in load or load["objective_selected"] !=
                    (load["name"] == case["load"]["objective_case"])):
                raise ValueError("single-objective summary implies load weighting")
        field = read_density_vtu(Path(str(prefix)+".vtu"), case)
        fields[case["name"]] = field
        entries = summary["response_constraints"]
        if len(entries) != 2:
            raise ValueError("missing stress response")
        phases = {}
        for phase, density in (("initial", np.full(field.shape, .4)), ("final", field)):
            values = {}
            for spec, entry in zip(case["constraints"], entries, strict=True):
                if entry["load_case"] != spec["load_case"]:
                    raise ValueError("stress scope order mismatch")
                query = deepcopy(case)
                query["constraints"] = [spec]
                expected = responses(query, density)["ks_maximum_von_mises_stress"]
                gap = abs(expected-entry[phase])/max(abs(expected), 1e-10)
                if gap > 2e-5:
                    raise ValueError(f"{phase} {spec['load_case']} stress gap {gap}")
                values[spec["load_case"]] = dict(value=entry[phase], relative_gap=gap)
            phases[phase] = values
        with Path(str(prefix)+".response-constraints.csv").open() as stream:
            rows = list(csv.DictReader(stream))
        for spec in case["constraints"]:
            scoped = [r for r in rows if r["load_case"] == spec["load_case"]]
            if len(scoped) != summary["iterations"]+1:
                raise ValueError("incomplete scoped stress history")
            for row in scoped:
                residual = (float(row["value"])-spec["upper_bound"])/spec["scale"]
                if abs(residual-float(row["normalized_residual"])) > 1e-10:
                    raise ValueError("incorrect stress residual")
        reports[case["name"]] = phases
    gap = float(np.max(np.abs(fields[first["name"]]-fields[reversed_case["name"]])))
    if gap > 1e-7:
        raise ValueError(f"case ordering changed first design: {gap}")
    model_case = deepcopy(first)
    for i, spec in enumerate(model_case["constraints"]):
        spec["type"] = f"stress_{i}"

    def model_responses(case, density):
        result = {}
        for i, spec in enumerate(case["constraints"]):
            query = deepcopy(case)
            query["constraints"] = [dict(spec, type="ks_maximum_von_mises_stress")]
            response = responses(query, density)
            result["compliance"] = response["compliance"]
            result[f"stress_{i}"] = response["ks_maximum_von_mises_stress"]
        return result

    expected, model_residuals = first_step(model_case, model_responses)
    update_gap = float(np.max(np.abs(expected-fields[first["name"]])))
    if update_gap > 2e-5:
        raise ValueError(f"independent MMA first step mismatch: {update_gap}")
    control = deepcopy(first)
    control["name"] = "two-stress-without-second"
    control["constraints"] = control["constraints"][:1]
    control_path = output/(control["name"]+".json")
    control_path.write_text(json.dumps(control, indent=2)+"\n")
    subprocess.run([sys.executable, str(ROOT/"tools/topd2.py"), "run", str(control_path),
                    "--executable", str(executable), "--backend", backend,
                    "--output-dir", str(output),
                    "--no-realization"], check=True, stdout=subprocess.DEVNULL, timeout=180)
    control_field = read_density_vtu(output/(control["name"]+".vtu"), control)
    constraint_effect = float(np.max(np.abs(control_field-fields[first["name"]])))
    if constraint_effect < 1e-6:
        raise ValueError("second stress bound did not affect the first update")
    a, b = (reports[c["name"]]["initial"] for c in (first, changed))
    if (abs(a["compression"]["value"]-b["compression"]["value"]) > 1e-10 or
            abs(a["transverse"]["value"]-b["transverse"]["value"]) < 1e-5):
        raise ValueError("support isolation failed")
    reports["ordering_density_gap"] = gap
    reports["first_step_density_gap"] = update_gap
    reports["first_step_model_residuals"] = model_residuals
    reports["second_constraint_density_effect"] = constraint_effect
    return reports


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--executable", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--backend", choices=("serial", "cuda"), default="serial")
    args = parser.parse_args()
    report = run(args.executable.resolve(), args.output.resolve(), args.backend)
    (args.output/"checks.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
