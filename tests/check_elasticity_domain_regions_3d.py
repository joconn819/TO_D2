#!/usr/bin/env python3
"""Validate generated 3D elasticity optimization with passive domain regions."""

import json
import math
from pathlib import Path
import sys
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "realization"))

from density_input import _decode_array  # noqa: E402


def read_hex_cell_density(path):
    root = ET.parse(path).getroot()
    piece = root.find("./UnstructuredGrid/Piece")
    if piece is None:
        raise AssertionError("VTU output has no mesh piece")
    cell_count = int(piece.attrib["NumberOfCells"])
    density_array = piece.find("./PointData/DataArray[@Name='density']")
    connectivity_array = piece.find("./Cells/DataArray[@Name='connectivity']")
    offsets_array = piece.find("./Cells/DataArray[@Name='offsets']")
    if density_array is None or connectivity_array is None or offsets_array is None:
        raise AssertionError("VTU output is missing hexahedral density data")
    compressor = root.attrib.get("compressor")
    point_density = _decode_array(density_array, compressor)
    connectivity = _decode_array(connectivity_array, compressor)
    offsets = _decode_array(offsets_array, compressor)
    if len(offsets) != cell_count or len(connectivity) != cell_count * 8:
        raise AssertionError("VTU output is not an all-hexahedron density grid")
    values = []
    start = 0
    for offset in offsets:
        point_ids = connectivity[start:offset]
        start = offset
        if len(point_ids) != 8:
            raise AssertionError("3D density output contains a non-hexahedron")
        values.append(sum(point_density[index] for index in point_ids) / 8.0)
    return values


def validate(prefix):
    prefix = Path(prefix)
    resolved = json.loads(
        Path(str(prefix) + ".resolved.json").read_text(encoding="utf-8")
    )
    summary = json.loads(
        Path(str(prefix) + ".optimization.json").read_text(encoding="utf-8")
    )
    role_map = json.loads(
        Path(str(prefix) + ".domain-regions.json").read_text(encoding="utf-8")
    )
    if len(resolved["domain_regions"]) != 2:
        raise AssertionError("resolved 3D case lost its named regions")
    nx, ny, nz = role_map["dimensions_xyz"]
    if role_map["dimensions_xyz"] != resolved["mesh"]["effective_subdivisions"]:
        raise AssertionError("archived 3D region map has incorrect dimensions")
    expected_iterations = resolved["optimization"]["iterations"]
    if summary["iterations"] != expected_iterations:
        raise AssertionError("3D regional elasticity case missed updates")
    if not math.isfinite(summary["initial_objective"]) or not math.isfinite(
            summary["final_objective"]):
        raise AssertionError("3D regional elasticity objective is not finite")
    target_volume = resolved["optimization"]["volume_fraction"]
    if not math.isclose(summary["volume_fraction"], target_volume,
                        rel_tol=0.0, abs_tol=1e-8):
        raise AssertionError("3D design-domain volume fraction is incorrect")
    density = read_hex_cell_density(Path(str(prefix) + ".vtu"))
    if len(density) != nx * ny * nz:
        raise AssertionError("3D density grid changed size")
    code_to_role = {int(code): role for code, role in role_map["role_codes"].items()}
    cell_roles = []
    for layer in role_map["layers_zyx_run_length_encoded"]:
        for row in layer:
            for code, count in row:
                cell_roles.extend([code_to_role[code]] * count)
    if len(cell_roles) != len(density):
        raise AssertionError("archived 3D run-length map has incorrect size")
    counts = {role: cell_roles.count(role)
              for role in ("design", "nondesign_solid", "nondesign_void")}
    if counts != role_map["role_counts"]:
        raise AssertionError("archived 3D role-map counts are inconsistent")
    active = []
    minimum_density = resolved["optimization"]["minimum_density"]
    for role, value in zip(cell_roles, density):
        if role == "nondesign_solid":
            if abs(value - 1.0) > 2e-6:
                raise AssertionError("nondesign-solid 3D role changed density")
        elif role == "nondesign_void":
            if abs(value - minimum_density) > 2e-6:
                raise AssertionError("nondesign-void 3D role changed density")
        else:
            active.append(value)
    if not active:
        raise AssertionError("3D case has no active design cells")
    if not math.isclose(sum(active) / len(active), target_volume,
                        rel_tol=0.0, abs_tol=2e-6):
        raise AssertionError("3D active density does not meet target volume")
    print(f"validated 3D passive elasticity roles for {prefix.name}")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("usage: check_elasticity_domain_regions_3d.py CASE_PREFIX")
    validate(sys.argv[1])

