#!/usr/bin/env python3
"""Check frozen L-bracket stress-region quadrature against its physical area."""

import json
from pathlib import Path

import numpy as np
from scipy.integrate import quad

ROOT = Path(__file__).resolve().parents[1]


def horizontal_length(y):
    if y >= .9:
        return 0.
    xmax = 1. if y < .4 else .4
    length = xmax
    if abs(y-.4) < .1:
        radius = np.sqrt(.1**2-(y-.4)**2)
        for center in (.4, .975):
            length -= max(0., min(xmax, center+radius)-max(0., center-radius))
    return length


def sample_count(n):
    j, i = np.indices((n, n))
    active = (i < 2*n//5) | (j < 2*n//5)
    count = 0
    for r in .5*(1+np.array([-1., 1.])/np.sqrt(3)):
        for s in .5*(1+np.array([-1., 1.])/np.sqrt(3)):
            x, y = (i+r)/n, (j+s)/n
            region = ((y < .9) & (np.hypot(x-.4, y-.4) >= .1) &
                      (np.hypot(x-.975, y-.4) >= .1))
            count += int(np.count_nonzero(active & region))
    return count


def main():
    area = sum(quad(horizontal_length, a, b, epsabs=1e-12, epsrel=1e-12)[0]
               for a, b in zip((0., .3, .4, .5), (.3, .4, .5, .9)))
    audit = json.loads((ROOT / "docs/assets/data/bracket-ks-corrected-20261222/audit.json").read_text())
    records = {}
    for n in (20, 40, 80, 160):
        count = sample_count(n)
        assert audit[f"serial/conservative-stress/{n}"]["sample_count"] == count
        measure = count/(4*n*n)
        records[f"2d_{n}"] = dict(samples=count, quadrature_area=measure,
                                  area_error=measure-area)
    for n, nz in ((20, 2), (40, 4)):
        count = sample_count(n)*2*nz
        path = ROOT / ("docs/assets/data/l-bracket-native-stress-3d-normalized-20261216/"
                       f"{n}x{n}x{nz}/optimization.json")
        assert json.loads(path.read_text())["sample_count"] == count
        records[f"3d_{n}_{nz}"] = dict(samples=count, quadrature_volume=count*.2/(8*n*n*nz))
    print(json.dumps(dict(physical_region_area=area, physical_region_volume=.2*area,
                          meshes=records), indent=2))


if __name__ == "__main__":
    main()
