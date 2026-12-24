#!/usr/bin/env python3
import json
from pathlib import Path
import sys
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"benchmarks"))
from l_bracket_stress_reference import LBracket
from l_bracket_threshold_limits import plane_stress


class BracketThresholdStressTest(unittest.TestCase):
    def test_full_solid_matches_density_reference(self):
        model = LBracket(20)
        mask = np.zeros((20, 20), dtype=bool)
        mask[tuple(model.origins.T)] = True
        spec = json.loads((ROOT/"cases/l-bracket-20x20-ks-stress-feasible.json").read_text())["constraints"][0]
        solid = plane_stress(20, mask, spec, model=model)
        density, _, _ = model.evaluate(np.ones(len(model.origins)), spec["ks_parameter"])
        self.assertAlmostEqual(solid["compliance"]/density["compliance"], 1, places=9)
        self.assertAlmostEqual(solid["regional_response"]["value"]/density["ks"], 1, places=9)
        self.assertGreaterEqual(solid["sampled_peak"] + 1e-9, density["sampled_maximum"])


if __name__ == "__main__":
    unittest.main()
