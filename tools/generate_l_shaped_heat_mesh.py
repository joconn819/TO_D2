#!/usr/bin/env python3
"""Generate a conformal structured L-shaped heat domain in Gmsh MSH 2.2."""

import argparse
from pathlib import Path


def generate(nx: int, ny: int, notch_fraction: float) -> str:
    if nx < 2 or ny < 2 or not (0.0 < notch_fraction < 1.0):
        raise ValueError("mesh dimensions and notch fraction are invalid")
    notch_x = round(notch_fraction * nx)
    notch_y = round(notch_fraction * ny)
    if (notch_x in (0, nx) or notch_y in (0, ny) or
            abs(notch_x / nx - notch_fraction) > 1e-12 or
            abs(notch_y / ny - notch_fraction) > 1e-12):
        raise ValueError("notch fraction must align with both grid axes")

    cells = [(x, y) for y in range(ny) for x in range(nx)
             if not (x >= notch_x and y >= notch_y)]
    used_nodes = sorted({(x + dx, y + dy) for x, y in cells
                         for dx, dy in ((0, 0), (1, 0), (1, 1), (0, 1))})
    node_id = {ij: i + 1 for i, ij in enumerate(used_nodes)}
    active = set(cells)

    # Direction order is bottom, right, top, left. The top-left edge is a
    # fixed-temperature sink, and the lower half of the right edge carries the
    # cited 100 W/m^2 heat flux; the remaining edges are insulated.
    directions = (
        ((0, -1), (0, 0), (1, 0), "bottom"),
        ((1, 0), (1, 0), (1, 1), "right"),
        ((0, 1), (1, 1), (0, 1), "top"),
        ((-1, 0), (0, 1), (0, 0), "left"),
    )
    boundaries = []
    for x, y in cells:
        for (dx, dy), first_offset, second_offset, side in directions:
            if (x + dx, y + dy) in active:
                continue
            group = 2
            if side == "top" and y == ny - 1 and x < notch_x:
                group = 1
            elif side == "right" and x == nx - 1 and y < ny - notch_y:
                group = 2
            else:
                group = 3
            first = node_id[(x + first_offset[0], y + first_offset[1])]
            second = node_id[(x + second_offset[0], y + second_offset[1])]
            boundaries.append((group, first, second))

    lines = [
        "$MeshFormat", "2.2 0 8", "$EndMeshFormat",
        "$PhysicalNames", "4",
        '1 1 "TopLeftSink"', '1 2 "RightFlux"',
        '1 3 "Insulated"', '2 4 "LDomain"', "$EndPhysicalNames",
        "$Nodes", str(len(used_nodes)),
    ]
    for (x, y), identifier in node_id.items():
        lines.append(f"{identifier} {x / nx:.17g} {y / ny:.17g} 0")
    lines.extend(("$EndNodes", "$Elements", str(len(boundaries) + len(cells))))
    element_id = 1
    for group, first, second in boundaries:
        lines.append(f"{element_id} 1 2 {group} 1 {first} {second}")
        element_id += 1
    for x, y in cells:
        corners = ((x, y), (x + 1, y), (x + 1, y + 1), (x, y + 1))
        nodes = " ".join(str(node_id[corner]) for corner in corners)
        lines.append(f"{element_id} 3 2 4 1 {nodes}")
        element_id += 1
    lines.extend(("$EndElements", ""))
    return "\n".join(lines)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--nx", type=int, default=32)
    parser.add_argument("--ny", type=int, default=32)
    parser.add_argument("--notch-fraction", type=float, default=0.5)
    args = parser.parse_args()
    try:
        mesh = generate(args.nx, args.ny, args.notch_fraction)
    except ValueError as error:
        parser.error(str(error))
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(mesh, encoding="ascii")


if __name__ == "__main__":
    main()
