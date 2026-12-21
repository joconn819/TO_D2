import json
from pathlib import Path
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
from case_config import CaseConfigError, load_case


class HeatKsObjectiveCaseTests(unittest.TestCase):
    def test_cases_and_invalid_options(self):
        for dim in (2, 3):
            case = json.loads((ROOT / f"cases/heat-ks-objective-{dim}d.json").read_text())
            with tempfile.TemporaryDirectory() as directory:
                path = Path(directory) / "case.json"
                def load():
                    path.write_text(json.dumps(case))
                    return load_case(path)
                self.assertEqual(load()["response"]["type"], "ks_maximum_temperature")
                case["response"]["ks_parameter"] = 0
                with self.assertRaises(CaseConfigError):
                    load()
                case["response"]["ks_parameter"] = 2
                case["optimizer"] = "OC"
                with self.assertRaises(CaseConfigError):
                    load()
                case["optimizer"] = "MMA"
                del case["response"]["region"]["name"]
                with self.assertRaises(CaseConfigError):
                    load()


if __name__ == "__main__":
    unittest.main()
