import csv
import json
import sys
import tempfile
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tests"))
sys.path.insert(0, str(ROOT / "tools"))

from case_config import load_case
from test_density_input import write_fixture
from check_realization_outputs import validate_realization_outputs


def make_case(output_directory, volume_fraction=1.0):
    return {
        "name": "realization-acceptance",
        "physics": "elasticity",
        "benchmark": "cantilever",
        "dimension": 2,
        "mesh": {"nx": 2, "ny": 1, "width": 2.0, "height": 1.0},
        "optimization": {"volume_fraction": volume_fraction},
        "realization": {
            "enabled": True,
            "threshold": 0.75,
            "extrusion_thickness": 0.05,
            "units": "m",
            "attachments": [
                {"name": "clamp-left", "kind": "support", "side": "left",
                 "start": 0, "end": 0},
                {"name": "traction-right", "kind": "load", "side": "right",
                 "start": 0, "end": 0},
            ],
        },
        "outputs": {"directory": str(output_directory)},
    }


class RealizationAcceptanceTests(unittest.TestCase):
    def make_artifacts(self, directory, volume_fraction=1.0):
        temporary = Path(directory)
        case = make_case(temporary, volume_fraction)
        case_path = temporary / "case.json"
        case_path.write_text(json.dumps(case), encoding="utf-8")
        resolved = load_case(case_path)
        prefix = temporary / case["name"]
        Path(str(prefix) + ".resolved.json").write_text(
            json.dumps(resolved), encoding="utf-8"
        )
        write_fixture(Path(str(prefix) + ".vtu"))
        with Path(str(prefix) + ".csv").open("w", newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow([
                "iteration", "compliance", "volume_fraction",
                "max_design_change", "material_interpolation",
                "material_parameter", "projection_beta", "gray_fraction",
            ])
            writer.writerow([0, 2.0, volume_fraction, 0.0, "SIMP", 3.0, 0.0, 0.2])
            writer.writerow([1, 1.0, volume_fraction, 0.005, "SIMP", 3.0, 0.0, 0.1])
        from boundary_attachments import BoundaryAttachment
        from realization_pipeline import realize_vtu_to_solid
        realize_vtu_to_solid(
            Path(str(prefix) + ".vtu"),
            profile_path=Path(str(prefix) + ".profile.json"),
            stl_path=Path(str(prefix) + ".stl"),
            record_path=Path(str(prefix) + ".realization.json"),
            source_run_id=case["name"], units="m", threshold=0.75,
            thickness=0.05,
            attachments=(
                BoundaryAttachment("clamp-left", "support", "left", ((0, 0),)),
                BoundaryAttachment("traction-right", "load", "right", ((1, 0),)),
            ),
        )
        Path(str(prefix) + ".reanalysis.json").write_text(json.dumps({
            "schema_version": 1,
            "analysis": "solid_only_elasticity",
            "material_model": "plane_strain",
            "dofs": 24,
            "retained_cells": 2,
            "compliance": 0.8,
            "maximum_displacement": 0.2,
            "relative_free_residual": 1e-12,
            "relative_vertical_force_imbalance": 1e-12,
        }), encoding="utf-8")
        return prefix, case_path

    def test_accepts_watertight_realization_with_feasible_optimization_history(self):
        with tempfile.TemporaryDirectory() as directory:
            prefix, case_path = self.make_artifacts(directory)
            summary = validate_realization_outputs(prefix, case_path)

        self.assertEqual(summary["retained_cells"], 1)
        self.assertEqual(summary["triangle_count"], 20)
        self.assertAlmostEqual(summary["realized_area_fraction"], 1.0)
        self.assertAlmostEqual(summary["solid_compliance"], 0.8)
        self.assertAlmostEqual(summary["relative_compliance_change"], -0.2)

    def test_rejects_realized_area_outside_target_tolerance(self):
        with tempfile.TemporaryDirectory() as directory:
            prefix, case_path = self.make_artifacts(directory, volume_fraction=0.4)
            with self.assertRaisesRegex(AssertionError, "realized area fraction"):
                validate_realization_outputs(prefix, case_path)

    def test_rejects_insufficient_compliance_improvement(self):
        with tempfile.TemporaryDirectory() as directory:
            prefix, case_path = self.make_artifacts(directory)
            history_path = Path(str(prefix) + ".csv")
            history_path.write_text(
                "iteration,compliance,volume_fraction\n0,1.0,1.0\n1,1.0,1.0\n",
                encoding="utf-8",
            )
            with self.assertRaisesRegex(AssertionError, "lower compliance"):
                validate_realization_outputs(prefix, case_path)

    def test_rejects_solid_reanalysis_with_unbalanced_force(self):
        with tempfile.TemporaryDirectory() as directory:
            prefix, case_path = self.make_artifacts(directory)
            path = Path(str(prefix) + ".reanalysis.json")
            result = json.loads(path.read_text(encoding="utf-8"))
            result["relative_vertical_force_imbalance"] = 1e-3
            path.write_text(json.dumps(result), encoding="utf-8")
            with self.assertRaisesRegex(AssertionError, "force balance"):
                validate_realization_outputs(prefix, case_path)

    def test_rejects_profile_missing_boundary_attachment_cells(self):
        with tempfile.TemporaryDirectory() as directory:
            prefix, case_path = self.make_artifacts(directory)
            path = Path(str(prefix) + ".profile.json")
            profile = json.loads(path.read_text(encoding="utf-8"))
            del profile["attachments"]
            path.write_text(json.dumps(profile), encoding="utf-8")
            with self.assertRaisesRegex(AssertionError, "attachment cells"):
                validate_realization_outputs(prefix, case_path)


if __name__ == "__main__":
    unittest.main()
