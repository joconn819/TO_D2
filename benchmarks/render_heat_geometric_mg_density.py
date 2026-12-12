#!/usr/bin/env python3
"""Render a 2D heat density VTU for a geometric-multigrid run."""

import argparse
import json
from pathlib import Path
import sys


REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "docs" / "scripts"))
from render_gallery import load_vtu, render_2d  # noqa: E402


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("vtu", type=Path, help="final density VTU from the heat run")
    parser.add_argument("output", type=Path, help="PNG path to write")
    args = parser.parse_args()

    resolved_path = args.vtu.with_name(args.vtu.name.removesuffix(".vtu") + ".resolved.json")
    resolved = json.loads(resolved_path.read_text(encoding="utf-8"))
    nx = resolved["mesh"]["nx"]
    ny = resolved["mesh"]["ny"]
    iterations = resolved["optimization"]["iterations"]
    points, cells = load_vtu(args.vtu)
    render_2d(
        points,
        cells,
        f"{nx}×{ny} heat · geometric MG",
        f"MMA · {iterations} updates · final density · thermal compliance",
        "heat",
        args.output,
    )


if __name__ == "__main__":
    main()
