"""Check nested energy and local correction bounds on analytic heat cases."""
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"benchmarks"))
try:
    import numpy as np
    from patch_indicator_reference import assess
except ImportError:
    np = None


@unittest.skipIf(np is None, "NumPy and SciPy required")
class PatchIndicatorTests(unittest.TestCase):
    def test_uniform_heat_exact_energy(self):
        # Unit source, x=0 sink, all other faces insulated.
        # Q1 is the nodal interpolant of T=x-x²/2 on this grid.
        for shape in ((4, 4), (4, 4, 4)):
            with self.subTest(shape=shape):
                result = assess(np.ones(shape), False)
                self.assertAlmostEqual(result["energy_error_squared"], 1/(16*shape[-1]**2), places=11)
                self.assertGreater(result["maximum_patch_effectivity"], 0)
                self.assertLessEqual(result["maximum_patch_effectivity"], 1+1e-7)
                self.assertGreaterEqual(result["overlapping_sum_effectivity"],
                                        result["maximum_patch_effectivity"])
                self.assertLessEqual(result["centered_nested_lower_bound"],
                                     result["certified_nested_lower_bound"]+1e-12)
                self.assertLessEqual(result["certified_nested_lower_bound"],
                                     result["energy_error_squared"]+1e-12)
                self.assertAlmostEqual(result["coefficient_nested_lower_bound"],
                                       result["energy_error_squared"], places=11)
                self.assertAlmostEqual(result["coefficient_nested_upper_bound"],
                                       result["energy_error_squared"], places=11)


if __name__ == "__main__":
    unittest.main()
