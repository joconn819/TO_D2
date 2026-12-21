from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "benchmarks"))
try:
    from l_bracket_material_solid_refinement import evaluate
except ModuleNotFoundError as error:
    if error.name not in ("numpy", "scipy"):
        raise
    evaluate = None


@unittest.skipIf(evaluate is None, "NumPy and SciPy required")
class RegionalSolidRefinementTests(unittest.TestCase):
    def test_fixed_geometry_and_equilibrium(self):
        directory = ROOT / "docs/assets/data/gmsh-bracket-solid-materials-20261221/serial"
        coarse, fine = evaluate(directory, 1), evaluate(directory, 2)
        self.assertAlmostEqual(coarse["compliance"], 110.41105806864, places=6)
        self.assertEqual(fine["solid_cells"], 4 * coarse["solid_cells"])
        self.assertEqual(fine["area"], coarse["area"])
        self.assertGreater(fine["compliance"], coarse["compliance"])
        self.assertLess(fine["free_residual"], 1e-8)
        with self.assertRaises(ValueError):
            evaluate(directory, 4)


if __name__ == "__main__":
    unittest.main()
