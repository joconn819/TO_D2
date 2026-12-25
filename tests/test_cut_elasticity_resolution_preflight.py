"""Check the cut-cell DoF preflight against the recorded model counts."""
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"benchmarks"))
try:
    from cut_elasticity_resolution_preflight import run
except ImportError:
    run = None


@unittest.skipIf(run is None, "NumPy required")
class CutElasticityPreflightTests(unittest.TestCase):
    def test_guard(self):
        result = run()
        self.assertEqual(result["archived_173x153_dofs"], [11440, 11436, 11424])
        self.assertTrue(all(row["exceeds_guard"] for row in result["proposed_192x192"]))
        self.assertFalse(result["solve_executed"])


if __name__ == "__main__":
    unittest.main()
