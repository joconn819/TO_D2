import unittest
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

try:
    from benchmarks.top88_reference import solve_mbb
except ImportError:
    solve_mbb = None


@unittest.skipIf(solve_mbb is None, "install benchmarks/reference-requirements.txt")
class Top88ReferenceTests(unittest.TestCase):
    def test_published_density_filter_mbb_case(self):
        result = solve_mbb(60, 20, 0.5, 3.0, 1.5, max_iterations=500)
        self.assertEqual(result["iterations"], 127)
        self.assertAlmostEqual(result["compliance"], 218.80322107276226, delta=0.05)
        self.assertAlmostEqual(result["volume_fraction"], 0.5, delta=3e-5)
        self.assertLessEqual(result["change"], 0.01)


if __name__ == "__main__":
    unittest.main()
