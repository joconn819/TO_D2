#!/usr/bin/env python3
"""Archive completed scientific-pair attempts without copying active runs."""

import argparse
import json
from pathlib import Path
import shutil

from c3_manifest_coverage import accepted


def archive(source, destination):
    destination.mkdir(parents=True, exist_ok=True)
    summary = {}
    for path in sorted(source.glob("*.execution.json")):
        name = path.name.removesuffix(".execution.json")
        execution = json.loads(path.read_text())
        run_dir = source / name
        target = destination / name
        target.mkdir(exist_ok=True)
        shutil.copy2(path, target / "execution.json")
        if (source / f"{name}.log").is_file():
            shutil.copy2(source / f"{name}.log", target / "runner.log")
        if run_dir.is_dir():
            for item in run_dir.iterdir():
                # Heat design fields are not required for the pair audit.
                if item.is_file() and ".design." not in item.name:
                    shutil.copy2(item, target / item.name)
        manifest_path = target / "scale-manifest.json"
        manifest = json.loads(manifest_path.read_text()) if manifest_path.exists() else None
        summary[name] = {
            "return_code": execution["return_code"],
            "timed_out": execution["timed_out"],
            "qualified_residual_volume": bool(manifest and accepted(manifest)),
        }
        if manifest:
            summary[name].update({
                key: manifest["measurements"].get(key) for key in (
                    "outer_iterations", "stop_reason", "final_objective",
                    "final_volume_fraction", "peak_host_rss_bytes",
                    "elapsed_wall_seconds")})
    (destination / "summary.json").write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()
    archive(args.source, args.destination)


if __name__ == "__main__":
    main()
