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
                "mesh": {"effective_subdivisions": [40, 20]},
                "discretization": {"polynomial_degree": 1},
                "optimization": {
                    "iterations": 1,
                    "change_tolerance": 0.0,
                    "design_filter": "two_field_density",
                    "filter_storage": "csr",
                    "filter_radius": 0.15,
                    "projection_mode": "single",
                    "material_interpolation": "SIMP",
                    "penalty": 3.0,
                    "penalty_final": 3.0,
                    "penalty_continuation_iterations": 0,
                    "regularization_weight": 0.1,
                    "regularization_weight_final": 0.3,
                    "regularization_continuation_iterations": 2,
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
                "material_interpolation,material_parameter,projection_beta,gray_fraction,"
                "beso_local_volume_multiplier_before_update,beso_local_volume_ks_violation,"
                "beso_local_volume_max_local_fraction,displacement_projection,"
                "displacement_constraint_residual,regularization_weight\n"
                "0,10,0.4,0,SIMP,3,0,0.5,0,0,0,0,0,0.1\n"
                "1,8,0.4,0.1,SIMP,3,0,0.4,0,0,0,0,0,0.2\n",
                encoding="utf-8",
            )
            Path(str(prefix) + ".timing.json").write_text(
                json.dumps({
                    "schema_version": 2,
                    "seconds": {
                        "application_initialization": 0.1,
                        "optimization_call": 1.0,
                        "optimization_loop": 0.8,
                        "output_files": 0.01,
                        "model_setup": 0.1,
                        "projection_volume_correction": 0.0,
                        "gradient_evaluation": 0.1,
                        "optimizer_update": 0.1,
                    },
                }), encoding="utf-8",
            )
            Path(str(prefix) + ".optimization.json").write_text(
                json.dumps({
                    "schema_version": 1,
                    "physics": "elasticity",
                    "filter_storage": "csr",
                    "optimization_dofs": 1722,
                    "filter_neighbor_count": 1,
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
