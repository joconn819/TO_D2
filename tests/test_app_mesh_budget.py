#!/usr/bin/env python3
"""Check the compiled CLI rejects oversized meshes before model allocation."""

import subprocess
import sys
import tempfile
from pathlib import Path


def main(executable):
    with tempfile.TemporaryDirectory() as temporary_directory:
        output_prefix = Path(temporary_directory) / "oversized" / "case"
        command = [
            str(executable), "--physics", "heat", "--backend", "serial",
            "--output-prefix", str(output_prefix), "--nx", "1000", "--ny", "1000",
            "--width", "1", "--height", "1", "--benchmark", "volume_to_sink",
            "--volume-fraction", "0.4", "--iterations", "1", "--filter-radius", "0.15",
            "--move-limit", "0.2", "--linear-solver", "CGJacobi", "--optimizer", "OC",
            "--operator-representation", "assembled", "--thermal-conductivity", "1",
            "--heat-source", "1", "--response-type", "thermal_compliance",
        ]
        result = subprocess.run(command, capture_output=True, text=True, check=False)
        if result.returncode == 0 or "memory-aware cell-count preflight limit" not in result.stderr:
            raise SystemExit(
                "compiled CLI did not reject an oversized mesh: "
                f"status={result.returncode}, stderr={result.stderr!r}"
            )


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("usage: test_app_mesh_budget.py PATH_TO_TOPD2")
    main(Path(sys.argv[1]))
