#!/usr/bin/env python3
"""Write a conformal, grid-aligned 2D L-bracket mesh in ASCII Gmsh 2.2."""

import argparse
from pathlib import Path


def generate(nx: int, ny: int, notch_fraction: float, load_length: float,
             *, regions: bool = False) -> str:
    if nx < 2 or ny < 2 or not (0.0 < notch_fraction < 1.0):
        raise ValueError("mesh dimensions and notch fraction are invalid")
    notch_x = round(notch_fraction * nx)
    notch_y = round(notch_fraction * ny)
    if (notch_x in (0, nx) or notch_y in (0, ny) or
            abs(notch_x / nx - notch_fraction) > 1e-12 or
            abs(notch_y / ny - notch_fraction) > 1e-12):
        raise ValueError("notch fraction must align with both grid axes")
    load_cells = round(load_length * nx)
    if (load_cells < 1 or abs(load_cells / nx - load_length) > 1e-12 or
            load_cells > nx - notch_x):
        raise ValueError("load segment must align and fit on the inner notch edge")

    cells = []
    for j in range(ny):
        for i in range(nx):
            if i >= notch_x and j >= notch_y:
                continue
            cells.append((i, j))
    used_nodes = sorted({(i + di, j + dj)
                         for i, j in cells for di, dj in
                         ((0, 0), (1, 0), (1, 1), (0, 1))})
    node_id = {ij: index + 1 for index, ij in enumerate(used_nodes)}

    # Direction order follows the counterclockwise cell-node ordering.
    directions = (
        ((0, -1), (0, 0), (1, 0), "bottom"),
        ((1, 0), (1, 0), (1, 1), "right"),
        ((0, 1), (1, 1), (0, 1), "top"),
        ((-1, 0), (0, 1), (0, 0), "left"),
    )
    active = set(cells)
    boundaries = []
    for i, j in cells:
        for (di, dj), first_offset, second_offset, side in directions:
            if (i + di, j + dj) in active:
                continue
            group = 3
            if side == "top" and j == ny - 1 and i < notch_x:
                group = 1
            elif side == "top" and j == notch_y - 1 and i >= nx - load_cells:
                group = 2
            first = node_id[(i + first_offset[0], j + first_offset[1])]
            second = node_id[(i + second_offset[0], j + second_offset[1])]
            boundaries.append((group, first, second))

    groups = (['2 4 "Foot"', '2 5 "Upright"', '2 6 "Pads"', '2 7 "KeepOut"']
              if regions else ['2 4 "LBracket"'])
    if regions and (nx < 20 or ny < 20 or notch_fraction != .4):
        raise ValueError("region fixture requires at least 20 cells per side and 40% arms")
    lines = [
        "$MeshFormat", "2.2 0 8", "$EndMeshFormat",
        "$PhysicalNames", str(3+len(groups)),
        '1 1 "TopSupport"', '1 2 "InnerLoad"',
        '1 3 "OtherBoundary"', *groups, "$EndPhysicalNames",
        "$Nodes", str(len(used_nodes)),
    ]
    for (i, j), identifier in node_id.items():
        lines.append(f"{identifier} {i / nx:.17g} {j / ny:.17g} 0")
    lines.extend(("$EndNodes", "$Elements", str(len(boundaries) + len(cells))))
    element_id = 1
    for physical_group, first, second in boundaries:
        lines.append(f"{element_id} 1 2 {physical_group} 1 {first} {second}")
        element_id += 1
    for i, j in cells:
        corners = ((i, j), (i + 1, j), (i + 1, j + 1), (i, j + 1))
        nodes = " ".join(str(node_id[corner]) for corner in corners)
        tag = 4
        if regions:
            pad_rows = max(1, ny // 40)
            if j >= ny-pad_rows or (notch_y-pad_rows <= j < notch_y and i >= nx-load_cells):
                tag = 6
            elif i >= nx-nx//10 and j < ny//10:
                tag = 7
            elif j >= notch_y:
                tag = 5
        lines.append(f"{element_id} 3 2 {tag} 1 {nodes}")
        element_id += 1
    lines.extend(("$EndElements", ""))
    return "\n".join(lines)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--nx", type=int, default=20)
    parser.add_argument("--ny", type=int, default=20)
    parser.add_argument("--notch-fraction", type=float, default=0.4,
                        help="leg width as a fraction of the outer dimensions")
    parser.add_argument("--load-length", type=float, default=0.05,
                        help="loaded inner-edge segment length as a fraction")
    parser.add_argument("--regions", action="store_true",
                        help="tag Foot, Upright, support/load Pads and a corner KeepOut")
    args = parser.parse_args()
    try:
        content = generate(args.nx, args.ny, args.notch_fraction,
                           args.load_length, regions=args.regions)
    except ValueError as error:
        parser.error(str(error))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(content, encoding="ascii")


if __name__ == "__main__":
    main()
