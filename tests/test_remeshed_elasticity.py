import importlib.util
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "realization"))
from remeshed_elasticity import remesh_elasticity


@unittest.skipUnless(all(importlib.util.find_spec(p) for p in ("numpy", "scipy", "meshpy")),
                     "optional NumPy, SciPy and MeshPy dependencies")
class RemeshedElasticityTests(unittest.TestCase):
    def test_square_tagged_load_and_support(self):
        mesh = """$MeshFormat
2.2 0 8
$EndMeshFormat
$PhysicalNames
3
1 1 "TopSupport"
1 2 "InnerLoad"
2 3 "Domain"
$EndPhysicalNames
$Nodes
4
1 0 0 0
2 1 0 0
3 1 1 0
4 0 1 0
$EndNodes
$Elements
3
1 1 2 1 1 1 4
2 1 2 2 2 2 3
3 3 2 3 3 1 2 3 4
$EndElements
"""
        profile = {"loops": [{"is_hole": False,
                   "points": [[0, 0], [1, 0], [1, 1], [0, 1], [0, 0]]}]}
        record = {"geometry": {"area": 1.}}
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/"square.msh"
            path.write_text(mesh)
            report, _ = remesh_elasticity(profile, record, path, .01,
                                           stress_region=lambda x, y: x >= 0)
            self.assertAlmostEqual(report["applied_moment"], -1.)
            self.assertLess(report["relative_moment_imbalance"], 1e-9)
            self.assertLess(report["relative_horizontal_force_imbalance"], 1e-9)
            regional = report["regional_response"]
            self.assertAlmostEqual(regional["sampled_area"], 1.)
            self.assertEqual(regional["sampled_extreme"], report["maximum_element_von_mises"])
            self.assertLess(regional["value"], regional["sampled_extreme"])
            with self.assertRaisesRegex(ValueError, "empty stress"):
                remesh_elasticity(profile, record, path, .1, stress_region=lambda x, y: x < 0)
            self.assertAlmostEqual(report["applied_vertical_force"], -1.)
            self.assertAlmostEqual(report["vertical_support_reaction"], 1., places=9)
            self.assertLess(report["relative_free_residual"], 1e-9)
            self.assertGreater(report["compliance"], 0)
            self.assertLessEqual(report["volume_weighted_von_mises_rms"],
                                 report["volume_weighted_von_mises_p4"])
            self.assertLessEqual(report["volume_weighted_von_mises_p4"],
                                 report["maximum_element_von_mises"])
            with self.assertRaisesRegex(ValueError, "distinct named"):
                remesh_elasticity(profile, record, path, .01, support="missing")


if __name__ == "__main__":
    unittest.main()
