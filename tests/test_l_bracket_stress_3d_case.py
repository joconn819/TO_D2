import json
from pathlib import Path
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
from case_config import CaseConfigError, load_case


class LBracketStress3DCaseTests(unittest.TestCase):
    def setUp(self):
        self.case = json.loads(
            (ROOT / "cases/l-bracket-3d-ks-stress-pilot.json").read_text())
        self.directory = tempfile.TemporaryDirectory()
        self.addCleanup(self.directory.cleanup)
        self.path = Path(self.directory.name) / "case.json"

    def load(self):
        self.path.write_text(json.dumps(self.case))
        return load_case(self.path)

    def test_valid_pilot(self):
        self.assertEqual(self.load()["mesh"]["effective_subdivisions"], [20, 20, 2])

    def test_scoped_compression_load(self):
        self.case = json.loads(
            (ROOT / "cases/l-bracket-compression-transverse-3d.json").read_text())
        resolved = self.load()
        self.assertEqual(resolved["load"]["cases"][0]["resultant"], [-1., 0., 0.])
        self.assertEqual([c["load_case"] for c in resolved["constraints"]],
                         ["compression", "transverse"])
        self.case["constraints"][1]["load_case"] = "compression"
        with self.assertRaises(CaseConfigError):
            self.load()

    def test_stationarity_tolerance(self):
        self.case["optimization"]["stationarity_tolerance"] = 1e-4
        self.assertEqual(self.load()["optimization"]["stationarity_tolerance"], 1e-4)
        for invalid in (0, -1, 1, True, "0.1"):
            self.case["optimization"]["stationarity_tolerance"] = invalid
            with self.assertRaises(CaseConfigError):
                self.load()

    def test_portable_solver_controls(self):
        self.case = json.loads(
            (ROOT / "cases/l-bracket-3d-portable-ks-stress.json").read_text())
        self.case["solver_options"] = {"relative_tolerance": 1e-12, "maximum_iterations": 500}
        self.assertEqual(self.load()["solver_options"], self.case["solver_options"])
        for options in ({"relative_tolerance": 0}, {"relative_tolerance": 1},
                        {"maximum_iterations": 0}, {"maximum_iterations": True}):
            self.case["solver_options"] = options
            with self.assertRaises(CaseConfigError):
                self.load()

    def test_portable_pilot_contract(self):
        self.case = json.loads(
            (ROOT / "cases/l-bracket-3d-portable-ks-stress.json").read_text())
        self.assertEqual(self.load()["linear_solver"], "CGJacobi")
        self.case["backend"] = "cuda"
        self.assertEqual(self.load()["backend"], "cuda")
        self.case["linear_solver"] = "SparseDirectUMFPACK"
        with self.assertRaises(CaseConfigError):
            self.load()

    def test_valid_refined_normalized_pilot(self):
        self.case = json.loads(
            (ROOT / "cases/l-bracket-40x40x4-ks-stress-pilot.json").read_text())
        self.assertEqual(self.load()["mesh"]["effective_subdivisions"], [40, 40, 4])
        self.assertEqual(self.load()["constraints"][0]["aggregation"],
                         "volume_normalized_log_mean_exp")

    def test_valid_third_rung_and_reject_excess_cells(self):
        self.case = json.loads(
            (ROOT / "cases/l-bracket-60x60x6-ks-stress-pilot.json").read_text())
        self.assertEqual(self.load()["mesh"]["effective_subdivisions"], [60, 60, 6])
        self.case["mesh"]["nz"] = 7
        with self.assertRaises(CaseConfigError):
            self.load()

    def test_reject_unsupported_settings(self):
        for section, key, value in [
            ("mesh", "depth", .3), ("mesh", "nx", 30),
            ("material", "poisson_ratio", .3),
            ("load", "vertical_resultant", -2),
            ("optimization", "penalty", 2),
            ("optimization", "iterations", 201),
            ("realization", "enabled", 1),
            ("realization", "threshold", 0),
            ("realization", "threshold", 1.1),
            ("realization", "solid_refinement_level", 2),
            ("outputs", "density_field", "invalid"),
        ]:
            with self.subTest(section=section, key=key):
                original = self.case.get(section, {}).copy()
                self.case.setdefault(section, {})[key] = value
                with self.assertRaises(CaseConfigError):
                    self.load()
                self.case[section] = original

    def test_solid_grid_cap(self):
        self.case["realization"] = {"enabled": True, "threshold": .35,
                                    "solid_refinement_level": 1}
        self.assertTrue(self.load()["realization"]["enabled"])
        self.case["mesh"].update(nx=40, ny=40, nz=4)
        with self.assertRaisesRegex(CaseConfigError, "solid refinement"):
            self.load()

    def test_reject_invalid_stress(self):
        self.case["constraints"][0]["ks_parameter"] = 0
        with self.assertRaises(CaseConfigError):
            self.load()
        self.case["constraints"][0]["ks_parameter"] = 2.0
        self.case["constraints"][0]["aggregation"] = "conservative_maximum"
        self.load()
        self.case["constraints"][0]["aggregation"] = "unknown"
        with self.assertRaisesRegex(CaseConfigError, "aggregation must be"):
            self.load()

    def test_signed_principal_bounds(self):
        for kind in ("ks_maximum_principal_stress", "ks_minimum_principal_stress"):
            if kind == "ks_minimum_principal_stress":
                del self.case["constraints"][0]["upper_bound"]
                self.case["constraints"][0]["lower_bound"] = -1.
            else:
                self.case["constraints"][0]["upper_bound"] = -1.
            self.case["constraints"][0]["type"] = kind
            key = "lower_bound" if "minimum" in kind else "upper_bound"
            self.assertEqual(self.load()["constraints"][0][key], -1.)
        del self.case["constraints"][0]["lower_bound"]
        self.case["constraints"][0]["upper_bound"] = -1.
        self.case["constraints"][0]["type"] = "ks_maximum_von_mises_stress"
        with self.assertRaises(CaseConfigError):
            self.load()

    def test_stress_objective_contract(self):
        self.case = json.loads(
            (ROOT / "cases/l-bracket-3d-von-mises-objective.json").read_text())
        self.assertEqual(self.load()["response"]["type"], "ks_maximum_von_mises_stress")
        self.case["response"]["ks_parameter"] = 0
        with self.assertRaises(CaseConfigError):
            self.load()
        self.case["response"]["ks_parameter"] = 2
        self.case["constraints"] = [{"type": "volume"}]
        with self.assertRaises(CaseConfigError):
            self.load()


if __name__ == "__main__":
    unittest.main()
