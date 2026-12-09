#!/usr/bin/env python3
"""Extract a uniform 2D VTU density field into a row-major (ny, nx) NumPy array.

This small bridge is separate from the independent FEM reference solver. It
uses VTK only to read the repository's VTU artifact, locates each cell by its
physical center, verifies the point-data density is constant on every Q1 cell,
and writes the physical cell density in [y, x] order.

Dependency: VTK Python bindings (tested with VTK 9.7). Example::

    python benchmarks/extract_vtu_cell_density.py density.vtu density.npy \
        --nx 80 --ny 80 --width 1 --height 1
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
from vtkmodules.util.numpy_support import vtk_to_numpy
from vtkmodules.vtkIOXML import vtkXMLUnstructuredGridReader


def extract(vtu_path: Path, nx: int, ny: int, width: float, height: float) -> np.ndarray:
    if nx < 1 or ny < 1 or width <= 0.0 or height <= 0.0:
        raise ValueError("nx, ny, width, and height must be positive")
    reader = vtkXMLUnstructuredGridReader()
    reader.SetFileName(str(vtu_path))
    reader.Update()
    grid = reader.GetOutput()
    if grid.GetNumberOfCells() != nx * ny:
        raise ValueError(
            f"expected {nx * ny} cells from {nx}x{ny} grid; "
            f"VTU contains {grid.GetNumberOfCells()}"
        )

    point_array = grid.GetPointData().GetArray("density")
    cell_array = grid.GetCellData().GetArray("density")
    if cell_array is not None:
        density_values = vtk_to_numpy(cell_array).astype(np.float64, copy=False)
        density_is_cell_data = True
    elif point_array is not None:
        density_values = vtk_to_numpy(point_array).astype(np.float64, copy=False)
        density_is_cell_data = False
    else:
        raise ValueError("VTU has no PointData or CellData array named 'density'")

    x_min, x_max, y_min, y_max, _z_min, _z_max = grid.GetBounds()
    if abs((x_max - x_min) - width) > max(width, 1.0) * 1e-7 or abs((y_max - y_min) - height) > max(height, 1.0) * 1e-7:
        raise ValueError("VTU bounds do not match the requested physical width and height")
    dx, dy = width / nx, height / ny
    result = np.full((ny, nx), np.nan, dtype=np.float64)
    spread_tolerance = 2e-6
    coordinate_tolerance = max(width, height, 1.0) * 1e-7

    for cell_id in range(grid.GetNumberOfCells()):
        cell = grid.GetCell(cell_id)
        points = [grid.GetPoint(cell.GetPointId(k)) for k in range(cell.GetNumberOfPoints())]
        xs = [point[0] for point in points]
        ys = [point[1] for point in points]
        x0, x1 = min(xs), max(xs)
        y0, y1 = min(ys), max(ys)
        if abs((x1 - x0) - dx) > coordinate_tolerance or abs((y1 - y0) - dy) > coordinate_tolerance:
            raise ValueError(f"cell {cell_id} is not a {dx}x{dy} uniform rectangle")

        center_x, center_y = 0.5 * (x0 + x1), 0.5 * (y0 + y1)
        i = int(round((center_x - x_min) / dx - 0.5))
        j = int(round((center_y - y_min) / dy - 0.5))
        if not (0 <= i < nx and 0 <= j < ny):
            raise ValueError(f"cell {cell_id} center maps outside the requested grid: {(i, j)}")
        if np.isfinite(result[j, i]):
            raise ValueError(f"multiple VTU cells map to logical cell {(i, j)}")

        if density_is_cell_data:
            value = float(density_values[cell_id])
        else:
            point_values = np.asarray(
                [density_values[cell.GetPointId(k)] for k in range(cell.GetNumberOfPoints())],
                dtype=np.float64,
            )
            if float(np.ptp(point_values)) > spread_tolerance:
                raise ValueError(f"density is not constant across Q1 cell {cell_id}")
            value = float(np.mean(point_values))
        if not np.isfinite(value) or value < -spread_tolerance or value > 1.0 + spread_tolerance:
            raise ValueError(f"invalid density {value} in VTU cell {cell_id}")
        result[j, i] = value

    if not np.all(np.isfinite(result)):
        raise ValueError(f"VTU did not cover {int(np.count_nonzero(~np.isfinite(result)))} cells")
    return np.clip(result, 0.0, 1.0)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("vtu", type=Path, help="input unstructured-grid VTU")
    parser.add_argument("output", type=Path, help="output NumPy .npy cell-density array")
    parser.add_argument("--nx", type=int, required=True)
    parser.add_argument("--ny", type=int, required=True)
    parser.add_argument("--width", type=float, required=True)
    parser.add_argument("--height", type=float, required=True)
    args = parser.parse_args()
    density = extract(args.vtu, args.nx, args.ny, args.width, args.height)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    np.save(args.output, density, allow_pickle=False)
    print(json.dumps({
        "output": str(args.output),
        "shape_y_x": list(density.shape),
        "minimum": float(np.min(density)),
        "maximum": float(np.max(density)),
        "mean": float(np.mean(density)),
        "dtype": str(density.dtype),
    }, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
