import json
from pathlib import Path
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
from trust_region_case import load_pilot


class TrustRegionCaseTests(unittest.TestCase):
    def test_heat_pilots_require_matching_physics(self):
        for method in ("slsqp", "trust-constr"):
            case = load_pilot(ROOT / f"cases/heat-{method}-pilot.json")
            self.assertEqual(case["physics"], "heat")
            with tempfile.TemporaryDirectory() as tmp:
                path = Path(tmp) / "bad.json"
                path.write_text(json.dumps(dict(case, physics="elasticity")))
                with self.assertRaises(ValueError):
                    load_pilot(path)

    def test_supported_methods_and_invalid_inputs(self):
        for method in ("slsqp", "trust-constr"):
            path = ROOT / f"cases/elasticity-{method}-pilot.json"
            case = load_pilot(path)
            self.assertIn(case["optimizer"], ("SLSQP", "TRUST_CONSTR"))
            with tempfile.TemporaryDirectory() as tmp:
                target = Path(tmp) / "case.json"
                for change in ({"iterations": 301}, {"mesh": {"nx": 32, "ny": 16}},
                               {"backend": "cuda"}, {"optimizer": "OC"}):
                    target.write_text(json.dumps(dict(case, **change)))
                    with self.assertRaises(ValueError):
                        load_pilot(target)


if __name__ == "__main__":
    unittest.main()
