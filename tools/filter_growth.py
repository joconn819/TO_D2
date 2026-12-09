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


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--cells', type=int, nargs='+', required=True,
                        help='cell counts per dimension, e.g. 512 256 or 40 40 40')
    parser.add_argument('--lengths', type=float, nargs='+', required=True,
                        help='physical domain lengths, one per dimension')
    parser.add_argument('--radius', type=float, required=True,
                        help='physical filter radius')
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


if __name__ == '__main__':
    main()
