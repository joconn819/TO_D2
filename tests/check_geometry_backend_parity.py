#!/usr/bin/env python3
"""Compare final 2D geometry artifacts from Serial and CUDA case runs."""

import json
import math
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "realization"))

from density_input import read_vtu_density  # noqa: E402


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def compare_float_lists(a, b, message, *, rel_tol=1e-10, abs_tol=1e-12):
    require(len(a) == len(b), message)
    require(all(math.isclose(float(x), float(y), rel_tol=rel_tol,
                             abs_tol=abs_tol) for x, y in zip(a, b)), message)


def compare(serial_prefix, cuda_prefix):
    serial_prefix = Path(serial_prefix)
    cuda_prefix = Path(cuda_prefix)
    serial_vtu = Path(str(serial_prefix) + ".vtu")
    cuda_vtu = Path(str(cuda_prefix) + ".vtu")
    serial_profile_path = Path(str(serial_prefix) + ".profile.json")
    cuda_profile_path = Path(str(cuda_prefix) + ".profile.json")
    serial_stl = Path(str(serial_prefix) + ".stl")
    cuda_stl = Path(str(cuda_prefix) + ".stl")
    for artifact in (serial_vtu, cuda_vtu, serial_profile_path,
                     cuda_profile_path, serial_stl, cuda_stl):
        require(artifact.is_file(), f"missing backend parity artifact: {artifact}")

    serial_grid = read_vtu_density(serial_vtu)
    cuda_grid = read_vtu_density(cuda_vtu)
    require((serial_grid.nx, serial_grid.ny) == (cuda_grid.nx, cuda_grid.ny),
            "Serial/CUDA density grids have different cell counts")
    for key in ("origin", "spacing", "dimensions"):
        compare_float_lists(getattr(serial_grid, key), getattr(cuda_grid, key),
                            f"Serial/CUDA density VTUs differ in {key}",
                            rel_tol=1e-6, abs_tol=1e-7)
    serial_density = [value for row in serial_grid.density for value in row]
    cuda_density = [value for row in cuda_grid.density for value in row]
    require(len(serial_density) == len(cuda_density),
            "Serial/CUDA density fields have different sizes")
    max_density_delta = max(abs(a - b) for a, b in zip(serial_density, cuda_density))
    require(max_density_delta <= 2e-7,
            f"Serial/CUDA final density difference is too large: {max_density_delta}")

    serial_profile = json.loads(serial_profile_path.read_text(encoding="utf-8"))
    cuda_profile = json.loads(cuda_profile_path.read_text(encoding="utf-8"))
    for key in ("format", "mesh_dimensions", "origin", "spacing", "dimensions",
                "mask", "attachments", "loops", "retained_cells"):
        require(serial_profile.get(key) == cuda_profile.get(key),
                f"Serial/CUDA realization profiles differ in {key}")

    require(serial_stl.read_bytes() == cuda_stl.read_bytes(),
            "Serial/CUDA realized STL files differ")
    print(f"Serial/CUDA density and realization artifacts match for {serial_prefix.name}; "
          f"maximum density delta {max_density_delta:.3g}")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        raise SystemExit(
            "usage: check_geometry_backend_parity.py SERIAL_PREFIX CUDA_PREFIX"
        )
    compare(sys.argv[1], sys.argv[2])
