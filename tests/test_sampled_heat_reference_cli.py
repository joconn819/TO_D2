#!/usr/bin/env python3
"""Exercise the case runner and compiled sampled-heat reference mode."""

import json
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


def run_case(app, case_path, output):
    command = [
        sys.executable, str(ROOT / "tools/topd2.py"), "run", str(case_path),
        "--executable", str(app), "--output-dir", str(output),
        "--no-realization",
    ]
    completed = subprocess.run(command, capture_output=True, text=True)
    if completed.returncode != 0:
        raise RuntimeError(
            f"case runner failed ({completed.returncode}):\n"
            f"{completed.stderr}\n{completed.stdout}"
        )
    name = json.loads(case_path.read_text(encoding="utf-8"))["name"]
    return json.loads((output / f"{name}.result.json").read_text(encoding="utf-8"))


def main():
    if len(sys.argv) != 2:
        raise SystemExit("usage: test_sampled_heat_reference_cli.py APP")
    app = Path(sys.argv[1]).resolve()
    if not app.is_file():
        raise SystemExit(f"compiled app does not exist: {app}")
    case = ROOT / "cases/implicit-ellipse-heat-reference.json"
    with tempfile.TemporaryDirectory(prefix="topd2-sampled-heat-") as tmp:
        temp = Path(tmp)
        output = temp / "outputs"
        result = run_case(app, case, output)
        name = "implicit-ellipse-heat-reference"
        resolved_path = output / f"{name}.resolved.json"
        sample_path = output / f"{name}.level-set.csv"
        resolved = json.loads(resolved_path.read_text(encoding="utf-8"))
        assert result["analysis"] == "sampled_implicit_heat_fixed_density"
        assert result["active_cells"] == 190
        assert result["intersected_cells"] == 60
        assert result["degrees_of_freedom"] == 223
        assert abs(result["inside_area"] - 0.9689810306298503) < 1e-12
        assert abs(result["thermal_compliance"] - 1.782350837600794) < 1e-11
        assert result["exterior_dirichlet_measure"] == 0.0
        assert result["relative_heat_balance"] < 1e-12
        assert result["relative_algebraic_residual"] < 1e-10
        assert resolved["mesh"]["samples_file"] == sample_path.name
        assert sample_path.is_file()

        natural_case = ROOT / "cases/implicit-clipped-circle-heat-natural-reference.json"
        selected_case = ROOT / "cases/implicit-clipped-circle-heat-xmin-dirichlet-reference.json"
        natural_result = run_case(
            app, natural_case, temp / "natural-output")
        selected_result = run_case(
            app, selected_case, temp / "selected-output")
        hot_case_data = json.loads(selected_case.read_text(encoding="utf-8"))
        hot_case_data["name"] = "implicit-clipped-circle-heat-xmin-hot-reference"
        hot_case_data["implicit_heat_reference"][
            "dirichlet_box_boundary_values"] = {"10": 1.0}
        hot_case_path = temp / f"{hot_case_data['name']}.json"
        shutil.copy2(
            selected_case.parent / hot_case_data["mesh"]["samples_file"],
            temp / hot_case_data["mesh"]["samples_file"],
        )
        hot_case_path.write_text(json.dumps(hot_case_data, indent=2) + "\n",
                                 encoding="utf-8")
        hot_result = run_case(app, hot_case_path, temp / "hot-output")
        half_source_data = json.loads(selected_case.read_text(encoding="utf-8"))
        half_source_data["name"] = "implicit-clipped-circle-heat-xmin-half-source"
        half_source_data["implicit_heat_reference"]["source"] = 2.0
        half_source_path = temp / f"{half_source_data['name']}.json"
        half_source_path.write_text(
            json.dumps(half_source_data, indent=2) + "\n", encoding="utf-8")
        half_source_result = run_case(
            app, half_source_path, temp / "half-source-output")
        assert natural_result["exterior_dirichlet_measure"] == 0.0
        assert 0.8 < selected_result["exterior_dirichlet_measure"] < 1.2
        assert abs(hot_result["exterior_dirichlet_measure"] -
                   selected_result["exterior_dirichlet_measure"]) < 1e-12
        assert abs(selected_result["thermal_compliance"] -
                   natural_result["thermal_compliance"]) > 1e-3
        assert abs(hot_result["thermal_compliance"] -
                   selected_result["thermal_compliance"]) > 1e-3
        assert hot_result["relative_algebraic_residual"] < 1e-10
        assert abs(half_source_result["thermal_compliance"] -
                   0.25 * selected_result["thermal_compliance"]) < 1e-10, (
                       half_source_result["thermal_compliance"],
                       selected_result["thermal_compliance"])
        assert half_source_result["relative_algebraic_residual"] < 1e-10
        print(json.dumps({
            "reference": result,
            "clipped_natural": {
                "exterior_dirichlet_measure": natural_result[
                    "exterior_dirichlet_measure"],
                "thermal_compliance": natural_result["thermal_compliance"],
            },
            "clipped_xmin_dirichlet": {
                "exterior_dirichlet_measure": selected_result[
                    "exterior_dirichlet_measure"],
                "thermal_compliance": selected_result["thermal_compliance"],
            },
            "clipped_xmin_hot": {
                "exterior_dirichlet_measure": hot_result[
                    "exterior_dirichlet_measure"],
                "thermal_compliance": hot_result["thermal_compliance"],
                "relative_heat_balance": hot_result["relative_heat_balance"],
                "relative_algebraic_residual": hot_result[
                    "relative_algebraic_residual"],
            },
            "clipped_xmin_half_source": {
                "thermal_compliance": half_source_result["thermal_compliance"],
                "relative_heat_balance": half_source_result[
                    "relative_heat_balance"],
                "relative_algebraic_residual": half_source_result[
                    "relative_algebraic_residual"],
            },
        }, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
