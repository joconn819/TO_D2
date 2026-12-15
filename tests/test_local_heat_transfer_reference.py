"""Checks for the independent local heat refinement fixture."""
import importlib.util
from pathlib import Path
import sys
import unittest

if importlib.util.find_spec('scipy') is not None:
    import numpy as np
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'benchmarks'))
    from local_heat_transfer_reference import Fixture, run


@unittest.skipUnless(importlib.util.find_spec('scipy'), 'NumPy and SciPy required')
class LocalHeatTransferTest(unittest.TestCase):
    def test_transfer_and_restart(self):
        result = run()
        self.assertEqual(result['checkpoint_replay_max_error'], 0)
        self.assertLess(result['directional_relative_error'], 1e-5)
        self.assertEqual(result['local']['hanging_nodes'], 4)
        self.assertGreaterEqual(result['quadratic']['compliance'], result['coarse']['compliance'])
        for rung in ('coarse', 'local', 'uniform'):
            values = result[rung]
            self.assertEqual(values['role_area'], {'design': 13/16, 'solid': 2/16, 'void': 1/16})
            self.assertEqual(values['sink_length'], 1)
            self.assertLess(values['free_residual'], 1e-9)
            self.assertLess(values['balance_error'], 1e-9)
            self.assertAlmostEqual(values['volume'], result['coarse']['volume'], places=12)

    def test_role_and_design_bounds(self):
        model = Fixture('local')
        with self.assertRaises(ValueError):
            model.evaluate(np.zeros(len(model.active)))
        with self.assertRaises(ValueError):
            Fixture('unknown')
        self.assertNotEqual(model.identity, Fixture('coarse').identity)


if __name__ == '__main__':
    unittest.main()
