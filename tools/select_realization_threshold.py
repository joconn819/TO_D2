#!/usr/bin/env python3
"""Select an exact cell-count threshold after restoring case attachments."""
import argparse
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "realization"))
from boundary_attachments import add_boundary_attachments
from density_input import read_vtu_density
from realization_profile import extract_profile
from case_config import load_case
from topd2 import _case_realization_attachments


def select_threshold(grid, attachments, target_cells):
    fixed = {cell for attachment in attachments for cell in attachment.cells}
    values = sorted((value for y, row in enumerate(grid.density)
                     for x, value in enumerate(row) if (x, y) not in fixed),
                    reverse=True)
    k = target_cells - len(fixed)
    if not 0 < k < len(values) or values[k - 1] <= values[k]:
        raise ValueError("target must lie between distinct nonattachment density values")
    threshold = (values[k - 1] + values[k]) / 2
    profile = extract_profile(grid, threshold)
    attached = add_boundary_attachments(profile, attachments)
    if attached.profile.retained_cells != target_cells:
        raise ValueError("selected threshold does not produce the requested cell count")
    return {"threshold": threshold, "retained_cells": target_cells,
            "attachment_added_cells": attached.added_cells}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", help="case with realization attachments")
    parser.add_argument("density_vtu", type=Path)
    parser.add_argument("target_cells", type=int)
    args = parser.parse_args()
    case = load_case(args.case)
    result = select_threshold(read_vtu_density(args.density_vtu),
                              _case_realization_attachments(case), args.target_cells)
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
