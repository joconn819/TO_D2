#!/usr/bin/env python3
"""Verify planar regional solid reanalysis against uniform native controls."""
import argparse
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "realization"))
from regional_solid_2d_q1 import analyse


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--executable", type=Path, required=True)
    p.add_argument("--backend", choices=("serial", "cuda"), required=True)
    args = p.parse_args()
    evidence = {}
    with tempfile.TemporaryDirectory() as directory:
        root = Path(directory)
        for physics in ("heat", "elasticity"):
            name = physics + "-regional-solid-2d"
            out = root / physics
            subprocess.run([sys.executable, str(ROOT / "tools/topd2.py"), "run",
                            str(ROOT / "cases" / (name + ".json")),
                            "--executable", str(args.executable), "--backend", args.backend,
                            "--output-dir", str(out)], check=True, stdout=subprocess.DEVNULL)
            prefix = out / name
            resolved = Path(str(prefix) + ".resolved.json")
            profile = Path(str(prefix) + ".profile.json")
            report = json.loads(Path(str(prefix) + ".reanalysis.json").read_text())
            case = json.loads(resolved.read_text())
            prop = "thermal_conductivity" if physics == "heat" else "young_modulus"
            key = "thermal_compliance" if physics == "heat" else "compliance"
            control = root / (physics + "-control.json")
            uniform = json.loads(json.dumps(case))
            for region in uniform["domain_regions"]:
                region.pop("material", None)
            uniform["material_table"] = {}
            control.write_text(json.dumps(uniform))
            uniform_value = analyse(control, profile)["metrics"][key]
            native = root / (physics + "-native.json")
            command = [str(args.executable), "--solid-output", str(native),
                       "--linear-solver", "CGJacobi", "--solver-tolerance", "1e-10",
                       "--solver-max-iterations", "3000"]
            if physics == "heat":
                command += ["--solid-heat-profile", str(profile), "--thermal-conductivity", "1",
                            "--heat-source", "1", "--heat-sink-y-center", ".5",
                            "--heat-sink-y-width", "1"]
            else:
                command += ["--solid-profile", str(profile), "--young-modulus", "1",
                            "--poisson-ratio", ".3", "--vertical-traction", "-1",
                            "--load-patch-y-center", ".5", "--load-patch-y-width", ".5"]
            subprocess.run(command, check=True, stdout=subprocess.DEVNULL)
            native_value = json.loads(native.read_text())[key]
            assert math.isclose(uniform_value, native_value, rel_tol=2e-8), (
                physics, uniform_value, native_value)
            for material in case["material_table"].values():
                material[prop] *= 2
            case["material"][prop] *= 2
            control.write_text(json.dumps(case))
            scaled = analyse(control, profile)["metrics"][key]
            value = report["metrics"][key]
            assert math.isclose(2 * scaled, value, rel_tol=2e-8)
            assert value < uniform_value
            invalid = json.loads(resolved.read_text())
            invalid["domain_regions"][0]["role"] = "nondesign_void"
            invalid["domain_regions"][0].pop("material")
            control.write_text(json.dumps(invalid))
            try:
                analyse(control, profile)
            except ValueError as error:
                assert "fixed solid or void" in str(error)
            else:
                raise AssertionError("fixed-void conflict was accepted")
            evidence[physics] = {"regional": value, "uniform_q1": uniform_value,
                                 "uniform_native": native_value, "scaled_regional": scaled,
                                 "retained_cells_by_material": report["retained_cells_by_material"],
                                 "relative_free_residual": report["metrics"]["relative_free_residual"]}
    print(json.dumps(evidence, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
