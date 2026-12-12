#!/usr/bin/env python3
"""Validate the generated 3D heat regional-role smoke case."""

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
    if role_map["dimensions_xyz"] != [6, 4, 3]:
        raise AssertionError("archived 3D region map has incorrect dimensions")
    if role_map["role_counts"] != {
        "design": 59, "nondesign_solid": 12, "nondesign_void": 1,
    }:
        raise AssertionError("archived 3D role map has incorrect cell counts")
    if summary["iterations"] != 3:
        raise AssertionError("3D regional case did not complete its updates")
    if not math.isfinite(summary["final_objective"]):
        raise AssertionError("3D regional objective is not finite")
    if not math.isclose(summary["volume_fraction"], 0.4,
                        rel_tol=0.0, abs_tol=1e-8):
        raise AssertionError("3D design-domain volume fraction is incorrect")
    if summary["final_objective"] >= summary["initial_objective"]:
        raise AssertionError("3D regional heat objective did not improve")
    density = read_hex_cell_density(Path(str(prefix) + ".vtu"))
    if len(density) != 72:
        raise AssertionError("3D density grid changed size")
    active = []
    for k in range(3):
        for j in range(4):
            for i in range(6):
                index = (k * 4 + j) * 6 + i
                value = density[index]
                if i == 3:
                    if abs(value - 1.0) > 2e-6:
                        raise AssertionError("nondesign-solid 3D role changed density")
                elif i == 0 and j == 0 and k == 0:
                    if abs(value - 0.001) > 2e-6:
                        raise AssertionError("nondesign-void 3D role changed density")
                else:
                    active.append(value)
    if len(active) != 59:
        raise AssertionError("3D active design-cell count is incorrect")
    if not math.isclose(sum(active) / len(active), 0.4,
                        rel_tol=0.0, abs_tol=2e-6):
        raise AssertionError("3D active density does not meet target volume")
    print(f"validated 3D passive role map and optimization for {prefix.name}")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("usage: check_heat_domain_regions_3d.py CASE_PREFIX")
    validate(sys.argv[1])

