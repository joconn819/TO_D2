import sys
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
from case_config import load_case


class MvpRealizationCaseTests(unittest.TestCase):
    def test_case_freezes_planar_cantilever_density_and_realization_inputs(self):
        case = load_case(ROOT / "cases/mvp-cantilever-solid.json")

        self.assertEqual(case["physics"], "elasticity")
        self.assertEqual(case["benchmark"], "cantilever")
        self.assertEqual(case["formulation"], "NAND")
        self.assertEqual(case["dimension"], 2)
        self.assertEqual(case["mesh"]["type"], "generated_rectangle")
        self.assertEqual((case["mesh"]["nx"], case["mesh"]["ny"]), (80, 40))
        self.assertEqual(case["load"]["patch"], {
            "center_y": 0.5, "center_z": 0.5,
            "width_y": 0.2, "width_z": 0.2,
        })
        self.assertEqual((case["mesh"]["width"], case["mesh"]["height"]),
                         (2.0, 1.0))
        self.assertEqual(case["optimizer"], "OC")
        self.assertEqual(case["linear_solver"], "CGJacobi")
        self.assertEqual(case["operator_representation"], "assembled")
        self.assertEqual(case["optimization"]["design_filter"], "two_field_density")
        self.assertEqual(case["optimization"]["volume_fraction"], 0.4)
        self.assertEqual(case["optimization"]["material_interpolation"], "SIMP")
        self.assertEqual(case["optimization"]["penalty"], 3.0)
        self.assertEqual(case["optimization"]["iterations"], 150)
        self.assertEqual(case["optimization"]["change_tolerance"], 0.01)
        realization = case["realization"]
        self.assertTrue(realization["enabled"])
        self.assertEqual(realization["threshold"], 0.5)
        self.assertEqual(realization["extrusion_thickness"], 0.05)
        self.assertEqual(realization["units"], "m")
        self.assertEqual(realization["attachments"], [
            {"name": "clamp-left", "kind": "support", "side": "left",
             "start": 0, "end": 39},
            {"name": "traction-right", "kind": "load", "side": "right",
             "start": 16, "end": 23},
        ])


if __name__ == "__main__":
    unittest.main()
