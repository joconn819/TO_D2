"""Keep preflight, the human-readable table and compiled capabilities in sync."""
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"tools"))
from case_config import optimizer_capabilities
import generate_optimizer_capabilities as generator
import render_optimizer_capabilities as table


class OptimizerRegistryTests(unittest.TestCase):
    def test_generated_files_current(self):
        self.assertEqual(generator.render_header(), generator.OUTPUT.read_text())
        self.assertEqual(table.render(), table.OUTPUT.read_text())

    def test_invalid_contracts(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory)/"registry.json"
            for key, bad in (("design_bounds", "binary"), ("requires_hessian", "false"),
                             ("requires_constraint_gradients", 1), ("constraint_kinds", ["volume"]*2),
                             ("maximum_inequality_constraints", 0), ("subproblem_solver", " ")):
                data = json.loads(generator.SOURCE.read_text())
                data["optimizers"][0][key] = bad
                path.write_text(json.dumps(data))
                with self.subTest(key=key), patch.object(generator, "SOURCE", path), self.assertRaises(ValueError):
                    generator.render_header()

    def test_explain_reports_solver_and_derivatives(self):
        for name in ("elasticity-native-ab-2d", "beso-connected-cantilever-2d",
                     "sand-sqp-elasticity-2d-8x4"):
            with self.subTest(name=name):
                output = subprocess.check_output([
                    sys.executable, ROOT/"tools/topd2.py", "validate", ROOT/f"cases/{name}.json",
                    "--explain"], text=True)
                report = json.loads(output)["optimizer_capabilities"]
                contract = optimizer_capabilities(report["name"])
                for key in ("design_bounds", "requires_objective_gradient",
                            "requires_constraint_gradients", "requires_hessian", "subproblem_solver",
                            "maximum_inequality_constraints", "equality_constraints"):
                    self.assertEqual(report[key], contract[key])
                self.assertEqual(set(report["inequality_constraint_kinds"]), contract["constraint_kinds"])
                self.assertIn(report["selected_formulation"], contract["formulations"])
                self.assertIn(report["selected_design_variables"], contract["design_variables"])
