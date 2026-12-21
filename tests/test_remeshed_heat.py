import importlib.util
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "realization"))
from remeshed_heat import remesh_heat


@unittest.skipUnless(all(importlib.util.find_spec(p) for p in ("numpy", "scipy", "meshpy")),
                     "optional NumPy, SciPy and MeshPy dependencies")
class RemeshedHeatTests(unittest.TestCase):
    def test_square_analytic_solution(self):
        profile = {
            "loops": [{"is_hole": False, "points": [[0, 0], [1, 0], [1, 1], [0, 1], [0, 0]]}],
            "attachments": [{"kind": "sink", "side": "left", "cells": [[0, 0]]}]}
        record = {"geometry": {"area": 1.}, "mesh": {"origin": [0, 0], "spacing": [1, 1]}}
        coarse, _ = remesh_heat(profile, record, .02)
        fine, _ = remesh_heat(profile, record, .001)
        # Uniform source and a full left sink give integral(T) = 1/3.
        self.assertLess(abs(fine["thermal_compliance"]-1/3), .001)
        self.assertLess(abs(fine["thermal_compliance"]-1/3),
                        abs(coarse["thermal_compliance"]-1/3))
        self.assertLess(fine["relative_free_residual"], 1e-10)
        self.assertLess(fine["relative_heat_imbalance"], 1e-10)

    def test_hole_and_area_check(self):
        profile = {
            "loops": [
                {"is_hole": False, "points": [[0, 0], [3, 0], [3, 3], [0, 3], [0, 0]]},
                {"is_hole": True, "points": [[1, 1], [1, 2], [2, 2], [2, 1], [1, 1]]}],
            "attachments": [{"kind": "sink", "side": "left", "cells": [[0, 0], [0, 1], [0, 2]]}]}
        record = {"geometry": {"area": 8.}, "mesh": {"origin": [0, 0], "spacing": [1, 1]}}
        report, _ = remesh_heat(profile, record, .1)
        self.assertAlmostEqual(report["area"], 8.)
        self.assertLess(report["relative_heat_imbalance"], 1e-10)
        record["geometry"]["area"] = 9.
        with self.assertRaisesRegex(ValueError, "area differs"):
            remesh_heat(profile, record, .1)


if __name__ == "__main__":
    unittest.main()
