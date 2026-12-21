import csv
from pathlib import Path
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "benchmarks"))
try:
    from l_bracket_realized_3d import evaluate
except ModuleNotFoundError as error:
    if error.name not in ("numpy", "scipy"):
        raise
    evaluate = None


@unittest.skipIf(evaluate is None, "NumPy and SciPy required")
class RealizedSolidTests(unittest.TestCase):
    density = ROOT / "docs/assets/data/l-bracket-native-stress-3d-normalized-20261216/20x20x2/density.csv"

    def test_threshold_and_connectivity(self):
        result = evaluate(self.density, 20, 2, .3)
        self.assertEqual(result["solid_cells"], 354)
        self.assertLess(result["relative_free_residual"], 1e-8)
        with self.assertRaisesRegex(ValueError, "not face connected"):
            evaluate(self.density, 20, 2, .5)

    def test_full_solid_matches_scaled_native_response(self):
        with self.density.open() as stream:
            rows = list(csv.DictReader(stream))
        with tempfile.NamedTemporaryFile(mode="w", suffix=".csv") as stream:
            writer = csv.DictWriter(stream, fieldnames=rows[0])
            writer.writeheader()
            for row in rows:
                row["density"] = "1"
                writer.writerow(row)
            stream.flush()
            result = evaluate(stream.name, 20, 2, 1)
        expected = 8335.098798547948 * (.001 + .999*.4**3)
        self.assertAlmostEqual(result["compliance"]/expected, 1, places=9)

    def test_fixed_mask_subdivision(self):
        coarse = evaluate(self.density, 20, 2, .3)
        fine = evaluate(self.density, 20, 2, .3, refinement=2)
        self.assertEqual(fine["solid_cells"], 8 * coarse["solid_cells"])
        self.assertAlmostEqual(fine["solid_volume"], coarse["solid_volume"])
        self.assertGreater(fine["compliance"], coarse["compliance"])
        self.assertLess(fine["relative_free_residual"], 1e-8)
        with self.assertRaisesRegex(ValueError, "refined grid exceeds"):
            evaluate(self.density, 40, 4, .3, refinement=2)


if __name__ == "__main__":
    unittest.main()
