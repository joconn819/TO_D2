#!/usr/bin/env python3
"""Audit and archive large in-memory realization probes."""

import argparse
import gzip
import hashlib
import json
from pathlib import Path
import shutil
import xml.etree.ElementTree as ET

from c3_manifest_coverage import accepted


def archive(source, destination):
    destination.mkdir(parents=True, exist_ok=True)
    summary = {}
    for path in sorted(source.glob("*.execution.json")):
        name = path.name.removesuffix(".execution.json")
        execution = json.loads(path.read_text())
        run = source / name
        manifest = json.loads((run / "scale-manifest.json").read_text())
        record = json.loads((run / f"{name}.realization.json").read_text())
        solid = json.loads((run / f"{name}.reanalysis.json").read_text())
        validation = record["validation"]
        residual = solid["relative_free_residual"]
        balance = solid.get("relative_heat_imbalance",
                            solid.get("relative_vertical_force_imbalance"))
        density_mode = manifest["protocol"]["current_cli_output"]["density_field"]
        if density_mode not in ("final", "none"):
            raise ValueError(f"unsupported density output mode for {name}: {density_mode}")
        density_vtu = run / f"{name}.vtu"
        density_vtu_present = density_vtu.is_file()
        density_vtu_valid = False
        if density_vtu_present:
            try:
                ET.parse(density_vtu)
                density_vtu_valid = True
            except ET.ParseError as error:
                raise ValueError(f"invalid density VTU for {name}: {error}") from error
        density_ok = (density_vtu_present == (density_mode == "final") and
                      (density_mode != "final" or density_vtu_valid))
        qualified = (execution["return_code"] == 0 and accepted(manifest) and
                     density_ok and validation["watertight"] and
                     validation["consistently_oriented"] and residual <= 1e-8 and
                     balance is not None and balance <= 1e-8)
        if not qualified:
            raise ValueError(f"{name} failed realization qualification")
        target = destination / name
        target.mkdir(exist_ok=True)
        hashes = {}
        for item in run.iterdir():
            if not item.is_file() or ".design." in item.name:
                continue
            if item.suffix == ".stl" or item.stat().st_size > 1024**2:
                digest = hashlib.sha256()
                with item.open("rb") as original, (target / (item.name + ".gz")).open("wb") as raw:
                    with gzip.GzipFile(fileobj=raw, mode="wb", mtime=0, filename="") as compressed:
                        while chunk := original.read(1024**2):
                            digest.update(chunk)
                            compressed.write(chunk)
                hashes[item.name] = digest.hexdigest()
            else:
                shutil.copy2(item, target / item.name)
        shutil.copy2(path, target / "execution.json")
        measurements = manifest["measurements"]
        summary[name] = {
            "qualified": qualified, "runner_seconds": execution["elapsed_seconds"],
            "app_peak_rss_bytes": measurements["peak_host_rss_bytes"],
            "optimization_residuals": measurements["true_linear_residuals"],
            "density_vtu_mode": density_mode,
            "density_vtu_present": density_vtu_present,
            "solid_free_residual": residual, "solid_balance_error": balance,
            "uncompressed_sha256": hashes,
        }
    (destination / "summary.json").write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()
    archive(args.source, args.destination)


if __name__ == "__main__":
    main()
