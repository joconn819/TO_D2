#!/usr/bin/env python3
"""Measure fixed uniform-density 3D L-bracket responses on the pilot grids."""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import resource
import subprocess
import tempfile
import time


def limit_memory():
    resource.setrlimit(resource.RLIMIT_AS, (4 * 1024**3, 4 * 1024**3))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--executable", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    executable = args.executable.resolve()
    environment = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1",
                       DEAL_II_NUM_THREADS="1", KOKKOS_NUM_THREADS="1")
    records = []
    with tempfile.TemporaryDirectory() as directory:
        for n, nz in ((20, 2), (20, 4), (40, 2), (40, 4)):
            prefix = Path(directory) / f"n{n}z{nz}"
            timing = Path(directory) / "rss.txt"
            command = [
                str(executable), "--l-bracket-stress-3d-pilot", str(prefix),
                "--nx", str(n), "--nz", str(nz), "--iterations", "0",
                "--volume-fraction", ".4", "--stress-upper-bound", "1e9",
                "--stress-scale", "1", "--ks-parameter", "2",
            ]
            start = time.monotonic()
            completed = subprocess.run(
                ["/usr/bin/time", "-f", "%M", "-o", str(timing), *command],
                check=True, capture_output=True, text=True, env=environment,
                preexec_fn=limit_memory, timeout=3600)
            result = json.loads(completed.stdout)
            if (result["relative_residual"] > 1e-8 or
                    abs(result["volume_fraction"] - .4) > 1e-10):
                raise RuntimeError(f"failed residual or volume gate for {n}×{n}×{nz}")
            samples = result["sample_count"]
            ks = result["final_ks_von_mises_stress"]
            records.append({
                "nx": n, "ny": n, "nz": nz, "dofs": result["dofs"],
                "sample_count": samples, "compliance": result["final_compliance"],
                "ks_maximum_stress": ks,
                "log_mean_exp_stress": ks - math.log(samples) / 2.,
                "relative_residual": result["relative_residual"],
                "volume_fraction": result["volume_fraction"],
                "elapsed_seconds": time.monotonic() - start,
                "peak_rss_kib": int(timing.read_text().strip()),
            })
    output = {"schema_version": 1, "density": .4, "ks_parameter": 2.,
              "executable_sha256": hashlib.sha256(executable.read_bytes()).hexdigest(),
              "records": records}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(output, indent=2) + "\n")


if __name__ == "__main__":
    main()
