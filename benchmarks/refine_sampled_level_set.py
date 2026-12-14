#!/usr/bin/env python3
"""Bilinearly subdivide a sampled level-set CSV by an integer factor."""

import argparse
import csv
import json
import math
from pathlib import Path


def read_grid(path: Path) -> list[list[float]]:
    with path.open(newline="", encoding="utf-8") as stream:
        rows = [[float(value) for value in row] for row in csv.reader(stream)]
    if not rows or not rows[0] or any(len(row) != len(rows[0]) for row in rows):
        raise ValueError("level-set CSV must be a nonempty rectangular grid")
    if any(not math.isfinite(value) for row in rows for value in row):
        raise ValueError("level-set CSV values must be finite")
    return rows


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", type=Path, help="case JSON defining mesh.nx and mesh.ny")
    parser.add_argument("level_set", type=Path, help="row-major nodal level-set CSV")
    parser.add_argument("output", type=Path, help="refined CSV output path")
    parser.add_argument("--factor", type=int, default=2)
    args = parser.parse_args()
    if args.factor < 1 or args.factor > 16:
        parser.error("--factor must be between 1 and 16")
    case = json.loads(args.case.read_text(encoding="utf-8"))
    nx, ny = case["mesh"]["nx"], case["mesh"]["ny"]
    grid = read_grid(args.level_set)
    if len(grid) != ny or len(grid[0]) != nx:
        raise ValueError("CSV dimensions do not match case mesh dimensions")
    factor = args.factor
    refined_nx, refined_ny = (nx - 1) * factor + 1, (ny - 1) * factor + 1
    rows = []
    for j in range(refined_ny):
        coarse_j, ty = divmod(j, factor)
        if coarse_j == ny - 1:
            coarse_j -= 1
            ty = factor
        fy = ty / factor
        row = []
        for i in range(refined_nx):
            coarse_i, tx = divmod(i, factor)
            if coarse_i == nx - 1:
                coarse_i -= 1
                tx = factor
            fx = tx / factor
            v00 = grid[coarse_j][coarse_i]
            v10 = grid[coarse_j][coarse_i + 1]
            v01 = grid[coarse_j + 1][coarse_i]
            v11 = grid[coarse_j + 1][coarse_i + 1]
            row.append((1 - fx) * (1 - fy) * v00 +
                       fx * (1 - fy) * v10 +
                       (1 - fx) * fy * v01 + fx * fy * v11)
        rows.append(row)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerows(rows)
    print(f"wrote {refined_nx}x{refined_ny} sampled level set to {args.output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
