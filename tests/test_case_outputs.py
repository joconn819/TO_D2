import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


class CaseOutputCheckerTests(unittest.TestCase):
    def test_density_output_none_keeps_history_and_timing_without_vtu(self):
        with tempfile.TemporaryDirectory() as directory:
            prefix = Path(directory) / "minimal-elasticity"
            resolved = {
                "name": prefix.name,
                "physics": "elasticity",
                "dimension": 2,
                "optimization": {
                    "iterations": 1,
                    "change_tolerance": 0.0,
                    "design_filter": "two_field_density",
                    "material_interpolation": "SIMP",
                    "penalty": 3.0,
                    "penalty_final": 3.0,
                    "penalty_continuation_iterations": 0,
                    "projection_mode": "single",
                    "projection_beta": 1.0,
                    "projection_beta_final": 1.0,
                    "projection_beta_continuation_iterations": 0,
                },
                "outputs": {"density_field": "none"},
            }
            Path(str(prefix) + ".resolved.json").write_text(
                json.dumps(resolved), encoding="utf-8"
            )
            Path(str(prefix) + ".csv").write_text(
                "iteration,compliance,volume_fraction,max_design_change,"
                "material_interpolation,material_parameter,projection_beta,gray_fraction\n"
                "0,10,0.4,0,SIMP,3,0,0.5\n"
                "1,8,0.4,0.1,SIMP,3,0,0.4\n",
                encoding="utf-8",
            )
            Path(str(prefix) + ".timing.json").write_text(
                json.dumps({
                    "schema_version": 1,
                    "seconds": {
                        "application_initialization": 0.1,
                        "optimization_call": 1.0,
                        "optimization_loop": 0.8,
                        "output_files": 0.01,
                    },
                }), encoding="utf-8",
            )
            Path(str(prefix) + ".optimization.json").write_text(
                json.dumps({
                    "schema_version": 1,
                    "physics": "elasticity",
                    "final_objective": 8.0,
                    "volume_fraction": 0.4,
                    "iterations": 1,
                    "stop_reason": "iteration_limit",
                }), encoding="utf-8",
            )

            result = subprocess.run(
                [sys.executable, str(ROOT / "tests/check_case_outputs.py"), str(prefix)],
                capture_output=True,
                text=True,
                check=False,
            )

        self.assertEqual(result.returncode, 0, result.stderr)


if __name__ == "__main__":
    unittest.main()
