"""Bounded independent response check for the archived optimized Q2 half-MBB."""

import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

try:
    from benchmarks.mbb_q2_reference import _read_density, solve_half_mbb_q2
    import vtkmodules  # noqa: F401
except ImportError:
    _read_density = None
    solve_half_mbb_q2 = None


@unittest.skipIf(solve_half_mbb_q2 is None,
                 "install benchmark NumPy/SciPy requirements and VTK bindings")
class MBBQ2ReferenceTests(unittest.TestCase):
    def test_archived_optimized_q2_field_matches_application_response(self):
        artifact = ROOT / "docs/assets/data/mbb-optimized-q1-q2-60x20/q2/density.vtu"
        result_file = ROOT / "docs/assets/data/mbb-optimized-q1-q2-60x20/q2/summary.json"
        independent_file = ROOT / "docs/assets/data/mbb-optimized-q1-q2-60x20/q2/independent-reference.json"
        import json

        density = _read_density(artifact, 60, 20)
        result = solve_half_mbb_q2(density)
        with result_file.open(encoding="utf-8") as stream:
            application = json.load(stream)
        with independent_file.open(encoding="utf-8") as stream:
            archived_reference = json.load(stream)

        self.assertEqual(result["degrees_of_freedom"], 9922)
        self.assertAlmostEqual(result["density_volume_fraction"], 0.5, delta=3e-5)
        self.assertAlmostEqual(
            result["compliance"], application["final_objective"], delta=2e-7
        )
        self.assertAlmostEqual(
            result["compliance"], archived_reference["compliance"], delta=1e-10
        )
        self.assertLessEqual(result["relative_free_residual"], 1e-8)
        self.assertLessEqual(result["relative_vertical_force_imbalance"], 1e-8)


if __name__ == "__main__":
    unittest.main()
