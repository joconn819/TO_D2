import importlib.util
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))


@unittest.skipUnless(importlib.util.find_spec("numpy"), "requires NumPy")
class ProjectionChecks(unittest.TestCase):
    def test_offsets_and_volume(self):
        import numpy as np
        from c3_projection_fields import check_densities
        raw = np.linspace(0, 1, 13)
        fields = {}
        for name, t in (("eroded", .6), ("intermediate", .5), ("dilated", .4)):
            left = np.tanh(4*t)
            fields[name] = ((left+np.tanh(4*(raw-t))) /
                            (left+np.tanh(4*(1-t)))).astype("float32").astype(float)
        volume = fields["dilated"].mean()
        self.assertLess(check_densities(fields, volume), 3e-7)
        with self.assertRaisesRegex(ValueError, "volume"):
            check_densities(fields, .5)
        fields["eroded"] = fields["intermediate"]
        with self.assertRaisesRegex(ValueError, "projection"):
            check_densities(fields, volume)
        fields["eroded"][0] = np.nan
        with self.assertRaisesRegex(ValueError, "invalid"):
            check_densities(fields, volume)


if __name__ == "__main__":
    unittest.main()
