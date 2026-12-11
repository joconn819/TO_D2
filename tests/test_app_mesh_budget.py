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

        q2_budget = command.copy()
        q2_budget[q2_budget.index("--nx") + 1] = "200"
        q2_budget[q2_budget.index("--ny") + 1] = "200"
        q2_budget.extend(["--fe-degree", "2"])
        result = subprocess.run(q2_budget, capture_output=True, text=True, check=False)
        if result.returncode == 0 or "memory-aware cell-count preflight limit" not in result.stderr:
            raise SystemExit(
                "compiled CLI did not apply the Q2 mesh budget: "
                f"status={result.returncode}, stderr={result.stderr!r}"
            )

        q2_3d_budget = command.copy()
        q2_3d_budget[q2_3d_budget.index("--nx") + 1] = "11"
        q2_3d_budget[q2_3d_budget.index("--ny") + 1] = "11"
        q2_3d_budget[q2_3d_budget.index("CGJacobi")] = "SparseDirectUMFPACK"
        q2_3d_budget.extend(
            ["--dimension", "3", "--nz", "9", "--depth", "1", "--fe-degree", "2"]
        )
        result = subprocess.run(
            q2_3d_budget, capture_output=True, text=True, check=False
        )
        if result.returncode == 0 or "memory-aware cell-count preflight limit" not in result.stderr:
            raise SystemExit(
                "compiled CLI did not apply the 3D direct Q2 mesh budget: "
                f"status={result.returncode}, stderr={result.stderr!r}"
            )

        q2_matrix_free = command.copy()
        q2_matrix_free[q2_matrix_free.index("--nx") + 1] = "8"
        q2_matrix_free[q2_matrix_free.index("--ny") + 1] = "6"
        q2_matrix_free[q2_matrix_free.index("assembled")] = "matrix_free_cpu"
        q2_matrix_free[q2_matrix_free.index("heat")] = "elasticity"
        q2_matrix_free[q2_matrix_free.index("volume_to_sink")] = "cantilever"
        q2_matrix_free[q2_matrix_free.index("1")] = "2"
        q2_matrix_free.extend(["--fe-degree", "2"])
        result = subprocess.run(
            q2_matrix_free, capture_output=True, text=True, check=False
        )
        if result.returncode == 0 or "matrix_free_cpu remains Q1-only" not in result.stderr:
            raise SystemExit(
                "compiled CLI did not reject Q2 with the native matrix_free_cpu operator: "
                f"status={result.returncode}, stderr={result.stderr!r}"
            )

        q2_3d_matrix_free = command.copy()
        q2_3d_matrix_free[q2_3d_matrix_free.index("--width") + 1] = "2"
        q2_3d_matrix_free[q2_3d_matrix_free.index("assembled")] = "matrix_free_cpu"
        q2_3d_matrix_free[q2_3d_matrix_free.index("heat")] = "elasticity"
        q2_3d_matrix_free[q2_3d_matrix_free.index("--benchmark") + 1] = "cantilever"
        q2_3d_matrix_free[q2_3d_matrix_free.index("--nx") + 1] = "2"
        q2_3d_matrix_free[q2_3d_matrix_free.index("--ny") + 1] = "2"
        q2_3d_matrix_free[q2_3d_matrix_free.index("--linear-solver") + 1] = "CGJacobi"
        q2_3d_matrix_free.extend(
            ["--dimension", "3", "--nz", "2", "--depth", "1", "--fe-degree", "2"]
        )
        result = subprocess.run(
            q2_3d_matrix_free, capture_output=True, text=True, check=False
        )
        if result.returncode == 0 or "matrix_free_cpu remains Q1-only" not in result.stderr:
            raise SystemExit(
                "compiled CLI did not reject 3D Q2 with the native matrix_free_cpu operator: "
                f"status={result.returncode}, stderr={result.stderr!r}"
            )


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("usage: test_app_mesh_budget.py PATH_TO_TOPD2")
    main(Path(sys.argv[1]))
