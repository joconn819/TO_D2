#!/usr/bin/env python3
"""Reanalyse a generated 3D voxel solid with its named regional materials."""

import argparse
import hashlib
import json
from pathlib import Path
import sys

try:
    import numpy as np
except ImportError:
    print("Regional solid reanalysis requires NumPy and SciPy. "
          "Run topd2.py with the reference Python environment.", file=sys.stderr)
    sys.exit(1)

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "benchmarks"))
from voxel_realization import read_voxel_realization_record  # noqa: E402


def regional_fields(case):
    """Map face-aligned physical region bounds to the x-fast voxel grid."""
    mesh = case["mesh"]
    dimension = case["dimension"]
    counts = tuple(mesh["effective_subdivisions"][:dimension])
    lengths = tuple(float(mesh[k]) for k in ("width", "height", "depth")[:dimension])
    origin = mesh["origin"][:dimension]
    shape = counts[::-1]
    scales = np.ones(shape)
    roles = np.zeros(shape, dtype=np.uint8)
    names = np.full(shape, "default", dtype=object)
    prop = "thermal_conductivity" if case["physics"] == "heat" else "young_modulus"
    for region in case["domain_regions"]:
        intervals = []
        for axis, count, length, offset in zip("xyz"[:dimension], counts, lengths, origin):
            positions = [(value - offset) * count / length for value in region["bounds"][axis]]
            if any(abs(value - round(value)) > 1e-8 for value in positions):
                raise ValueError("regional bounds must align with cell faces")
            lo, hi = map(round, positions)
            if not 0 <= lo < hi <= count:
                raise ValueError("regional bounds lie outside the mesh")
            intervals.append(slice(lo, hi))
        index = tuple(reversed(intervals))
        roles[index] = {"design": 0, "nondesign_solid": 1, "nondesign_void": 2}[region["role"]]
        name = region.get("material", "default")
        names[index] = name
        scales[index] = (1.0 if name == "default" else
                         case["material_table"][name][prop] / case["material"][prop])
    return scales, roles, names


def analyse(case_path, record_path):
    case = json.loads(case_path.read_text(encoding="utf-8"))
    record = read_voxel_realization_record(record_path)
    mesh = case["mesh"]
    counts = mesh["effective_subdivisions"][:3]
    lengths = [mesh[k] for k in ("width", "height", "depth")]
    if (case["dimension"] != 3 or mesh["type"] != "generated_box" or
            record["mesh"]["dimensions"] != counts or
            not np.allclose(record["mesh"]["origin"], mesh["origin"], rtol=0, atol=1e-12) or
            not np.allclose(record["mesh"]["physical_dimensions"], lengths, rtol=1e-12, atol=0) or
            record["source_run_id"] != case["name"]):
        raise ValueError("realization does not match the resolved case")
    artifact = record.get("mask_artifact")
    if not artifact:
        raise ValueError("a verified binary mask artifact is required")
    mask = np.frombuffer((record_path.parent / artifact["file"]).read_bytes(),
                         dtype=np.uint8).reshape(tuple(reversed(counts))).astype(bool)
    scales, roles, names = regional_fields(case)
    if np.any(mask & (roles == 2)) or np.any(~mask & (roles == 1)):
        raise ValueError("realization conflicts with a fixed solid or void region")
    if not np.any(mask):
        raise ValueError("solid is empty")
    nx, ny, nz = counts
    if case["physics"] == "heat":
        ranges = case["load"]["sink_patch_3d"]["ranges"]
        ys = [i for i in range(ny) if ranges["y"][0] <= (i + .5) / ny <= ranges["y"][1]]
        zs = [i for i in range(nz) if ranges["z"][0] <= (i + .5) / nz <= ranges["z"][1]]
        ys = ys or [min(ny - 1, int(sum(ranges["y"]) * .5 * ny))]
        zs = zs or [min(nz - 1, int(sum(ranges["z"]) * .5 * nz))]
        if not all(mask[z, y, 0] for z in zs for y in ys):
            raise ValueError("solid does not preserve the entire heat sink")
        from heat_volume_to_sink_3d_reference import solve
    else:
        if not np.all(mask[:, :, 0]):
            raise ValueError("solid does not preserve the entire support face")
        patch = case["load"]["patch"]
        def intersecting(count, center, width):
            lo, hi = center - width / 2, center + width / 2
            return [i for i in range(count) if i / count < hi - 1e-12 and
                    (i + 1) / count > lo + 1e-12]
        ys = intersecting(ny, patch["center_y"], patch["width_y"])
        zs = intersecting(nz, patch["center_z"], patch["width_z"])
        if not all(mask[z, y, nx - 1] for z in zs for y in ys):
            raise ValueError("solid does not preserve the entire traction patch")
        from elasticity_3d_q1_reference import solve
    # A retained voxel is fully solid. Removed voxels have no stiffness or source.
    solid_case = json.loads(json.dumps(case))
    solid_case["mesh"].update(zip(("nx", "ny", "nz"), counts))
    solid_case["optimization"]["minimum_stiffness_ratio"] = 0.0
    solid_case["optimization"]["minimum_conductivity_ratio"] = 0.0
    options = {"material_scales": scales, "solid_mask": mask}
    if case["physics"] == "elasticity":
        poisson = np.full(mask.shape, case["material"]["poisson_ratio"])
        for name, properties in case["material_table"].items():
            poisson[names == name] = properties["poisson_ratio"]
        options["material_poisson"] = poisson
    result = solve(solid_case, np.ones(mask.shape), **options)
    if result["relative_free_residual"] > 1e-8:
        raise ArithmeticError("regional solid solve failed the residual gate")
    for key in ("relative_heat_imbalance", "relative_force_imbalance", "relative_moment_imbalance"):
        if key in result and result[key] > 1e-7:
            raise ArithmeticError(f"regional solid solve failed {key}")
    volumes = {name: int(np.count_nonzero(mask & (names == name))) for name in sorted(set(names[mask]))}
    return {
        "schema_version": 1,
        "method": "independent_scipy_q1_regional_voxel_solid",
        "physics": case["physics"],
        "resolved_case_sha256": hashlib.sha256(case_path.read_bytes()).hexdigest(),
        "realization_record_sha256": hashlib.sha256(record_path.read_bytes()).hexdigest(),
        "mask_sha256": artifact["sha256"],
        "retained_voxels_by_material": volumes,
        "metrics": result,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", type=Path)
    parser.add_argument("record", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    try:
        result = analyse(args.case, args.record)
        args.output.write_text(json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n",
                               encoding="utf-8")
    except (ImportError, OSError, ValueError, ArithmeticError, RuntimeError) as error:
        print(f"regional solid reanalysis failed: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
