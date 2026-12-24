"""Compare dense and sparse independent Q1 heat assembly on an asymmetric field."""
import importlib.util
import json
from pathlib import Path
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location(
    "heat_reference", ROOT / "benchmarks/heat-two-hotspot-reference.py")
reference = importlib.util.module_from_spec(spec)
spec.loader.exec_module(reference)


class SparseReferenceTest(unittest.TestCase):
    def test_dense_sparse_agree(self):
        case = json.loads((ROOT / "cases/heat-two-sinks-2d.json").read_text())
        case["mesh"].update(nx=12, ny=16)
        density = np.linspace(0.1, 0.95, 12 * 16).reshape(16, 12)
        dense = reference.solve(case, density, sparse=False)
        sparse = reference.solve(case, density, sparse=True)
        for key in ("thermal_compliance", "maximum_temperature", "sink_heat_rates",
                    "raw_sink_boundary_gradient_rates"):
            np.testing.assert_allclose(dense[key], sparse[key], rtol=1e-10, atol=1e-11)
        self.assertLess(sparse["relative_heat_imbalance"], 1e-10)


if __name__ == "__main__":
    unittest.main()
