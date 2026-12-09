#!/usr/bin/env python3
"""Compare an assembled reference with a matrix-free operator run."""

import csv
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "docs" / "scripts"))
from render_gallery import load_vtu


def read_history(prefix):
    with Path(str(prefix) + ".csv").open(newline="", encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream))
    if not rows:
        raise SystemExit(f"empty optimization history: {prefix}.csv")
    return rows


def compare_histories(reference, candidate):
    if len(reference) != len(candidate):
        raise SystemExit("operator runs have different iteration counts")
    objective_column = "compliance" if "compliance" in reference[0] else "objective"
    if objective_column not in candidate[0]:
        raise SystemExit("operator runs report different objective columns")
    columns = (objective_column, "volume_fraction", "max_design_change",
               "material_parameter", "projection_beta", "gray_fraction")
    maximum_deltas = {column: 0.0 for column in columns}
    for index, (reference_row, candidate_row) in enumerate(
        zip(reference, candidate)
    ):
        if reference_row["iteration"] != candidate_row["iteration"]:
            raise SystemExit(f"iteration mismatch at history row {index}")
        if reference_row["material_interpolation"] != candidate_row[
            "material_interpolation"
        ]:
            raise SystemExit(f"material interpolation mismatch at row {index}")
        for column in columns:
            a = float(reference_row[column])
            b = float(candidate_row[column])
            delta = abs(a - b)
            maximum_deltas[column] = max(maximum_deltas[column], delta)
            if not math.isclose(a, b, rel_tol=1e-9, abs_tol=1e-11):
                raise SystemExit(
                    f"{column} differs at iteration {reference_row['iteration']}: "
                    f"assembled={a}, matrix_free={b}"
                )
    return maximum_deltas


def compare_densities(reference_prefix, candidate_prefix):
    _, reference_cells = load_vtu(Path(str(reference_prefix) + ".vtu"))
    _, candidate_cells = load_vtu(Path(str(candidate_prefix) + ".vtu"))
    if len(reference_cells) != len(candidate_cells):
        raise SystemExit("operator runs have different density cell counts")
    deltas = [abs(a[1] - b[1])
              for a, b in zip(reference_cells, candidate_cells)]
    maximum = max(deltas, default=0.0)
    rms = math.sqrt(sum(delta * delta for delta in deltas) / max(1, len(deltas)))
    if maximum > 1e-10:
        raise SystemExit(f"density fields differ: maximum absolute delta {maximum}")
    return maximum, rms


def main(reference_prefix, candidate_prefix):
    history_deltas = compare_histories(
        read_history(reference_prefix), read_history(candidate_prefix)
    )
    objective_delta = history_deltas.get(
        "compliance", history_deltas.get("objective", 0.0)
    )
    density_maximum, density_rms = compare_densities(
        reference_prefix, candidate_prefix
    )
    print(
        "operator parity passed: "
        f"max objective delta={objective_delta:.3e}, "
        f"max density delta={density_maximum:.3e}, density RMS={density_rms:.3e}"
    )


if __name__ == "__main__":
    if len(sys.argv) != 3:
        raise SystemExit(
            "usage: compare_operator_runs.py ASSEMBLED_PREFIX MATRIX_FREE_PREFIX"
        )
    main(Path(sys.argv[1]), Path(sys.argv[2]))
