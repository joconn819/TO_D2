#!/usr/bin/env python3
"""Check the archived fixed-solid regional stress refinement measurements."""
import argparse
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def check(directory):
    result = {}
    for dim in (2, 3):
        levels = []
        for refinement in (1, 2, 3):
            row = json.loads((directory / f"{dim}d-r{refinement}.json").read_text())
            if isinstance(row, list):
                row = row[0]
            assert "error" not in row and row["refinement"] == refinement
            residual = row.get("free_residual", row.get("relative_free_residual"))
            assert math.isfinite(residual) and residual < 1e-8
            mean, rms = row["region_mean_von_mises"], row["region_rms_von_mises"]
            peak = row.get("optimization_region_peak", row.get("optimization_region_sampled_maximum"))
            assert 0 < mean <= rms <= peak
            levels.append((mean, rms, peak))
        last_change = abs(levels[-1][1] / levels[-2][1] - 1)
        assert last_change < .01
        assert levels[-1][2] > levels[-2][2]
        result[f"{dim}d"] = {"last_rms_relative_change": last_change,
                             "last_region_peak_relative_change": levels[-1][2] / levels[-2][2] - 1}
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, nargs="?",
                        default=ROOT / "docs/assets/data/l-bracket-region-stress-20261221")
    args = parser.parse_args()
    print(json.dumps(check(args.directory), indent=2))
