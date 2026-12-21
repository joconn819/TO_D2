#!/usr/bin/env python3
"""Verify regional voxel reanalysis against uniform native and scaling controls."""
import argparse
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "realization"))
from regional_solid_q1 import analyse


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--executable", type=Path, required=True)
    p.add_argument("--backend", choices=("serial", "cuda"), required=True)
    args = p.parse_args()
    evidence = {}
    with tempfile.TemporaryDirectory() as directory:
        root = Path(directory)
        for physics in ("heat", "elasticity"):
            name = physics + "-regional-solid-3d"
            case_path = ROOT / "cases" / (name + ".json")
            out = root / physics
            subprocess.run([sys.executable, str(ROOT / "tools/topd2.py"), "run",
                            str(case_path), "--executable", str(args.executable),
                            "--backend", args.backend, "--output-dir", str(out)],
                           check=True, stdout=subprocess.DEVNULL)
            prefix = out / name
            resolved = Path(str(prefix) + ".resolved.json")
            record = Path(str(prefix) + ".realization.json")
            report = json.loads(Path(str(prefix) + ".reanalysis.json").read_text())
            assert report["mask_sha256"] == json.loads(record.read_text())["mask_artifact"]["sha256"]
            case = json.loads(resolved.read_text())
            prop = "thermal_conductivity" if physics == "heat" else "young_modulus"
            key = "thermal_compliance" if physics == "heat" else "compliance"
            uniform = json.loads(json.dumps(case))
            for region in uniform["domain_regions"]:
                region.pop("material", None)
            uniform["material_table"] = {}
            control = root / (physics + "-uniform.json")
            control.write_text(json.dumps(uniform))
            value = analyse(control, record)["metrics"][key]
            native_path = root / (physics + "-native.json")
            command = [str(args.executable), "--solid-output", str(native_path),
                       "--linear-solver", "CGJacobi", "--solver-tolerance", "1e-10",
                       "--solver-max-iterations", "3000"]
            if physics == "heat":
                command += ["--solid-heat-voxel-record", str(record),
                            "--thermal-conductivity", str(case["material"][prop]),
                            "--heat-source", "1", "--heat-sink-y-min", "0",
                            "--heat-sink-y-max", "1", "--heat-sink-z-min", "0",
                            "--heat-sink-z-max", "1"]
            else:
                command += ["--solid-voxel-record", str(record),
                            "--young-modulus", str(case["material"][prop]),
                            "--poisson-ratio", str(case["material"]["poisson_ratio"]),
                            "--vertical-traction", "-1", "--load-patch-y-center", ".5",
                            "--load-patch-y-width", ".5", "--load-patch-z-center", ".5",
                            "--load-patch-z-width", ".5"]
            subprocess.run(command, check=True, stdout=subprocess.DEVNULL)
            native = json.loads(native_path.read_text())[key]
            assert math.isclose(value, native, rel_tol=2e-8), (physics, value, native)
            doubled = json.loads(json.dumps(case))
            doubled["material"][prop] *= 2
            for material in doubled["material_table"].values():
                material[prop] *= 2
            control.write_text(json.dumps(doubled))
            scaled = analyse(control, record)["metrics"][key]
            actual = report["metrics"][key]
            assert math.isclose(2 * scaled, actual, rel_tol=2e-8), (physics, scaled, actual)
            assert actual < value, (physics, actual, value)
            invalid = json.loads(json.dumps(case))
            invalid["domain_regions"][0]["role"] = "nondesign_void"
            invalid["domain_regions"][0].pop("material")
            control.write_text(json.dumps(invalid))
            try:
                analyse(control, record)
            except ValueError as error:
                assert "fixed solid or void" in str(error)
            else:
                raise AssertionError("fixed-void conflict was accepted")
            evidence[physics] = {"regional": actual, "uniform_q1": value,
                                 "uniform_native": native, "scaled_regional": scaled,
                                 "retained_voxels_by_material": report["retained_voxels_by_material"],
                                 "relative_free_residual": report["metrics"]["relative_free_residual"]}
    print(json.dumps(evidence, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
