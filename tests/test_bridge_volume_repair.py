"""Check bridge repair sensitivities and archived solid masks."""
import json
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"benchmarks"))
try:
    import numpy as np
    from bridge_volume_repair import cell_energies, verify
except ImportError:
    np = None

FIELDS = ROOT/"docs/assets/data/bridge-reference-20261216"
RESULTS = ROOT/"docs/assets/data/bridge-volume-repair-20261224/results.json"


@unittest.skipIf(np is None, "NumPy and SciPy required")
class BridgeVolumeRepairTests(unittest.TestCase):
    def test_energy_derivative(self):
        for name in ("bridge-2d", "bridge-3d"):
            with self.subTest(name=name):
                data = json.loads((FIELDS/f"{name}.json").read_text())
                rho = np.full(tuple(data["counts"][::-1]), .6)
                direction = np.random.default_rng(7).uniform(-1, 1, rho.shape)
                energy = cell_energies(data, rho)
                analytic = -(1-data["minimum_modulus"])*np.sum(energy*direction)
                h = 1e-6
                plus = cell_energies(data, rho+h*direction, with_compliance=True)[1]
                minus = cell_energies(data, rho-h*direction, with_compliance=True)[1]
                finite = (plus-minus)/(2*h)
                self.assertAlmostEqual(analytic, finite, delta=1e-5*max(1, abs(finite)))

    def test_saved_masks(self):
        results = json.loads(RESULTS.read_text())
        self.assertEqual(len(results), 4)
        for name, record in results.items():
            with self.subTest(name=name):
                data = json.loads((FIELDS/f"{name}.json").read_text())
                verify(data, record)
                damaged = dict(record, mask=list(record["mask"]))
                damaged["mask"][0] = 0 if damaged["mask"][0] else 1
                with self.assertRaises(ValueError):
                    verify(data, damaged)


if __name__ == "__main__":
    unittest.main()
