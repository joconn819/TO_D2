"""Reference-environment checks for structured coarse-to-fine transfer."""
import json
from pathlib import Path
import sys
import tempfile
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "benchmarks"), str(ROOT / "tools")]
from case_config import load_case, structured_design_domain_identity
from prolong_scaled_mma_3d import transfer


class TransferTest(unittest.TestCase):
    def test_projected_spectral_phase_case(self):
        case = load_case(ROOT / "cases/c3-projected-spectral-phase-3d-pilot.json")
        self.assertTrue(case["optimization"]["spectral_gradient"])
        self.assertEqual(case["optimization"]["regularization_type"], "phase_field")
        self.assertEqual(case["optimizer"], "OC")

    def test_uniform_transfer_and_identity(self):
        source_case = ROOT / "cases/c3-mma-scaled-3d-coarse.json"
        target_case = ROOT / "cases/c3-mma-scaled-3d-large.json"
        case = load_case(source_case)
        identity, count, order = structured_design_domain_identity(case, source_case)
        source = dict(dimension=3, effective_subdivisions=[32, 16, 16],
                      design_domain_identity=identity, design_order=order,
                      values=[.4]*count)
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "design.json"
            path.write_text(json.dumps(source))
            result, alpha = transfer(path, source_case, target_case)
            self.assertEqual(result["effective_subdivisions"], [64, 32, 32])
            self.assertEqual(len(result["values"]), 64*32*32)
            x = np.asarray(result["values"])
            self.assertLess(np.ptp(x), 1e-12)
            eta, beta = .4, 8.
            projected = (np.tanh(beta*eta)+np.tanh(beta*(x-eta))) / (
                np.tanh(beta*eta)+np.tanh(beta*(1-eta)))
            self.assertAlmostEqual(float(projected.mean()), .4, places=11)
            self.assertTrue(0 <= alpha <= 1)
            source["design_domain_identity"] = "invalid"
            path.write_text(json.dumps(source))
            with self.assertRaisesRegex(ValueError, "does not match"):
                transfer(path, source_case, target_case)


if __name__ == "__main__":
    unittest.main()
