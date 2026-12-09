#!/usr/bin/env python3
"""Exact structured-grid density-filter CSR entry forecast without allocation."""

import argparse
import math


def estimate(subdivisions, lengths, radius):
    spacings = [length / count for count, length in zip(subdivisions, lengths)]
    reaches = [min(n - 1, math.ceil(radius / h))
               for n, h in zip(subdivisions, spacings)]
    entries = 0
    if len(subdivisions) == 2:
        nx, ny = subdivisions
        rx, ry = reaches
        dx, dy = spacings
        for oy in range(-ry, ry + 1):
            for ox in range(-rx, rx + 1):
                if math.hypot(ox * dx, oy * dy) < radius:
                    entries += (nx - abs(ox)) * (ny - abs(oy))
    else:
        nx, ny, nz = subdivisions
        rx, ry, rz = reaches
        dx, dy, dz = spacings
        for oz in range(-rz, rz + 1):
            for oy in range(-ry, ry + 1):
                for ox in range(-rx, rx + 1):
                    distance = math.sqrt((ox * dx) ** 2 + (oy * dy) ** 2 +
                                         (oz * dz) ** 2)
                    if distance < radius:
                        entries += ((nx - abs(ox)) * (ny - abs(oy)) *
                                    (nz - abs(oz)))
    return entries, spacings


def measure_traversal(subdivisions, spacings, radius):
    """Count entries by walking each cell's bounded local stencil."""
    reaches = [min(n - 1, math.ceil(radius / h))
               for n, h in zip(subdivisions, spacings)]
    total = 0
    for z in range(subdivisions[2]) if len(subdivisions) == 3 else range(1):
        for y in range(subdivisions[1]):
            for x in range(subdivisions[0]):
                x0, x1 = max(0, x - reaches[0]), min(subdivisions[0] - 1, x + reaches[0])
                y0, y1 = max(0, y - reaches[1]), min(subdivisions[1] - 1, y + reaches[1])
                z0, z1 = ((max(0, z - reaches[2]),
                           min(subdivisions[2] - 1, z + reaches[2]))
                          if len(subdivisions) == 3 else (0, 0))
                for iz in range(z0, z1 + 1):
                    for iy in range(y0, y1 + 1):
                        for ix in range(x0, x1 + 1):
                            distance = math.sqrt(
                                ((ix - x) * spacings[0]) ** 2 +
                                ((iy - y) * spacings[1]) ** 2 +
                                (((iz - z) * spacings[2]) ** 2
                                 if len(subdivisions) == 3 else 0.0))
                            if distance < radius:
                                total += 1
    return total


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--cells', type=int, nargs='+', required=True,
                        help='cell counts per dimension, e.g. 512 256 or 40 40 40')
    parser.add_argument('--lengths', type=float, nargs='+', required=True,
                        help='physical domain lengths, one per dimension')
    parser.add_argument('--radius', type=float, required=True,
                        help='physical filter radius')
    parser.add_argument('--measure', action='store_true',
                        help='also count by enumerating each row neighborhood')
    args = parser.parse_args()
    if len(args.cells) not in (2, 3) or len(args.cells) != len(args.lengths):
        parser.error('provide matching 2D or 3D cell counts and lengths')
    if any(n < 1 for n in args.cells) or any(l <= 0 for l in args.lengths) or args.radius <= 0:
        parser.error('cell counts, lengths, and radius must be positive')
    entries, spacings = estimate(args.cells, args.lengths, args.radius)
    cells = math.prod(args.cells)
    print(f'cells: {cells}')
    print(f'spacings: {", ".join(f"{v:.9g}" for v in spacings)}')
    print(f'nonzero CSR entries: {entries}')
    print(f'column+weight bytes (12 B/entry): {entries * 12}')
    print(f'column+weight GiB: {entries * 12 / 1024**3:.6f}')
    print(f'32-bit entry-index limit: {entries <= 2**31 - 1}')
    if args.measure:
        measured = measure_traversal(args.cells, spacings, args.radius)
        print(f'enumerated row-neighbor count: {measured}')
        print(f'prediction matches enumeration: {entries == measured}')


if __name__ == '__main__':
    main()
