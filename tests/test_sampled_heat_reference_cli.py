#!/usr/bin/env python3
"""Exercise the case runner and compiled sampled-heat reference mode."""

import json
import subprocess
import sys
import tempfile
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


def main():
    if len(sys.argv) != 2:
        raise SystemExit("usage: test_sampled_heat_reference_cli.py APP")
    app = Path(sys.argv[1]).resolve()
    if not app.is_file():
        raise SystemExit(f"compiled app does not exist: {app}")
    case = ROOT / "cases/implicit-ellipse-heat-reference.json"
    with tempfile.TemporaryDirectory(prefix="topd2-sampled-heat-") as tmp:
        output = Path(tmp) / "outputs"
        command = [
            sys.executable, str(ROOT / "tools/topd2.py"), "run", str(case),
            "--executable", str(app), "--output-dir", str(output),
            "--no-realization",
        ]
        completed = subprocess.run(command, capture_output=True, text=True)
        if completed.returncode != 0:
            raise RuntimeError(
                f"case runner failed ({completed.returncode}):\n"
                f"{completed.stderr}\n{completed.stdout}"
            )
        name = "implicit-ellipse-heat-reference"
        result_path = output / f"{name}.result.json"
        resolved_path = output / f"{name}.resolved.json"
        sample_path = output / f"{name}.level-set.csv"
        result = json.loads(result_path.read_text(encoding="utf-8"))
        resolved = json.loads(resolved_path.read_text(encoding="utf-8"))
        assert result["analysis"] == "sampled_implicit_heat_fixed_density"
        assert result["active_cells"] == 190
        assert result["intersected_cells"] == 60
        assert result["degrees_of_freedom"] == 223
        assert abs(result["inside_area"] - 0.9689810306298503) < 1e-12
        assert abs(result["thermal_compliance"] - 1.782350837600794) < 1e-11
        assert result["relative_heat_balance"] < 1e-12
        assert result["relative_algebraic_residual"] < 1e-10
        assert resolved["mesh"]["samples_file"] == sample_path.name
        assert sample_path.is_file()
        print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
