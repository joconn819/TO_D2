import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from audit_beso_realization import audit


class AuditBesoRealizationTest(unittest.TestCase):
    def fixture(self, mask):
        count = sum(map(sum, mask))
        profile = {"mask": mask, "retained_cells": count,
                   "attachments": [{"name": "support", "cells": [[0, 0]]}]}
        geometry = {"validation": {"watertight": True, "consistently_oriented": True,
                                    "positive_volume": True, "volume_relative_error": 0.0}}
        solid = {"retained_cells": count, "relative_free_residual": 1e-10,
                 "relative_vertical_force_imbalance": 1e-10}
        return profile, geometry, solid

    def test_connected_mask(self):
        self.assertTrue(audit(*self.fixture([[1, 1], [0, 0]]), 0.5)["passed"])

    def test_point_contact_and_unbalanced_solid(self):
        profile, geometry, solid = self.fixture([[1, 0], [0, 1]])
        solid["relative_vertical_force_imbalance"] = 0.1
        result = audit(profile, geometry, solid, 0.5)
        self.assertEqual(result["checkerboards"], 1)
        self.assertFalse(result["checks"]["one_component"])
        self.assertFalse(result["checks"]["solid_force_balance"])
        self.assertFalse(result["passed"])


if __name__ == "__main__":
    unittest.main()
