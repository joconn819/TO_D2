#!/usr/bin/env python3
"""Audit all large robust-field triples before archiving their compressed VTUs."""

import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path
import sys

import numpy as np

from c3_archive_pairs import archive
from c3_manifest_coverage import GRIDS, accepted

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "realization"))
from density_input import read_vtu_density
from density_grid_3d import read_vtu_density_3d


FIELDS = ("intermediate", "eroded", "dilated")


def check_densities(densities, volume):
    middle = densities["intermediate"]
    if any(rho.shape != middle.shape or not np.all((rho >= 0) & (rho <= 1))
           for rho in densities.values()):
        raise ValueError("invalid density field")
    raw = .5 + np.arctanh((2*middle-1)*np.tanh(2.))/4.
    errors = []
    for field, threshold in (("eroded", .6), ("dilated", .4)):
        left = np.tanh(4*threshold)
        expected = (left + np.tanh(4*(raw-threshold))) / (left + np.tanh(4*(1-threshold)))
        errors.append(float(np.max(np.abs(expected-densities[field]))))
    if max(errors) > 3e-7:
        raise ValueError("inconsistent projection fields")
    if not abs(float(densities["dilated"].mean()) - volume) <= 1e-7:
        raise ValueError("inconsistent dilated volume")
    return max(errors)


def check_grid(source, physics, dim):
    grid = f"{physics}-{dim}d"
    fields, densities = {}, {}
    reference = None
    for field in FIELDS:
        name = f"c3-output-{grid}-{field}"
        run = source / name
        execution = json.loads((source / f"{name}.execution.json").read_text())
        manifest = json.loads((run / "scale-manifest.json").read_text())
        def read(suffix):
            return json.loads((run / f"{name}.{suffix}.json").read_text())
        if execution["return_code"] or execution["timed_out"] or not accepted(manifest):
            raise ValueError(f"{name} failed the scale gates")
        tags = dict(response="eroded", volume_fraction="dilated",
                    regularization="intermediate", gray_fraction=field, density=field)
        if (read("optimization")["projection_fields"] != tags or
                read("volumes")["projection_field"] != "dilated" or
                read("resolved")["outputs"]["projection_field"] != field):
            raise ValueError(f"{name} has inconsistent field labels")
        with (run / f"{name}.csv").open() as stream:
            rows = list(csv.DictReader(stream))
        if ([float(row["projection_beta"]) for row in rows] != [2., 3., 4.] or
                any(not 0 <= float(row["volume_fraction"]) <= .401 for row in rows)):
            raise ValueError(f"{name} failed the history gate")
        controls = [{k: v for k, v in row.items() if k != "gray_fraction"} for row in rows]
        if reference is not None and controls != reference:
            raise ValueError(f"{name} changed the optimization history")
        reference = controls
        reader = read_vtu_density if dim == 2 else read_vtu_density_3d
        vtu = run / f"{name}.vtu"
        rho = np.asarray(reader(vtu).density)
        if rho.shape != GRIDS[physics, dim][::-1]:
            raise ValueError(f"{name} has incorrect grid dimensions")
        gray = float(np.mean((rho > .1) & (rho < .9)))
        if not abs(gray - float(rows[-1]["gray_fraction"])) < 1e-12:
            raise ValueError(f"{name} has inconsistent gray fraction")
        fields[field] = dict(mean=float(rho.mean()), gray_fraction=gray,
                             vtu_sha256=hashlib.sha256(vtu.read_bytes()).hexdigest())
        densities[field] = rho
    volume = float(reference[-1]["volume_fraction"])
    return dict(fields=fields, history_except_gray_identical=True, volume=volume,
                max_projection_error=check_densities(densities, volume))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()
    report = {f"{p}-{d}d": check_grid(args.source, p, d) for p, d in GRIDS}
    args.destination.mkdir(parents=True, exist_ok=False)
    archive(args.source, args.destination)
    for path in args.destination.glob("*/*.vtu"):
        path.with_suffix(".vtu.gz").write_bytes(gzip.compress(path.read_bytes(), mtime=0))
        path.unlink()
    (args.destination / "fields.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
