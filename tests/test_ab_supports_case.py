"""Exercise the bounded A/B pilot through the case runner."""
import importlib.util
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
CASE = ROOT / "cases/elasticity-ab-supports-2d.json"


@unittest.skipUnless(importlib.util.find_spec("numpy") and importlib.util.find_spec("scipy"),
                     "A/B pilot requires NumPy and SciPy")
class ABSupportsCaseTest(unittest.TestCase):
    def cli(self, *args):
        return subprocess.run([sys.executable, str(ROOT / "tools/topd2.py"), *map(str, args)],
                              text=True, capture_output=True, check=False)

    def test_run_and_validation(self):
        validated = self.cli("validate", CASE, "--explain")
        self.assertEqual(validated.returncode, 0, validated.stderr)
        self.assertEqual(json.loads(validated.stdout)["capabilities"]["backend"], "serial")
        with tempfile.TemporaryDirectory() as directory:
            result = self.cli("run", CASE, "--output-dir", directory)
            self.assertEqual(result.returncode, 0, result.stderr)
            prefix = Path(directory) / "elasticity-ab-supports-2d"
            report = json.loads(Path(str(prefix) + ".optimization.json").read_text())
            self.assertTrue(report["success"])
            self.assertEqual(len(report["design"]), 32)
            self.assertTrue(all(c["residual"] < 1e-6 for c in report["constraints"]))
            self.assertTrue(Path(str(prefix) + ".csv").is_file())
            self.assertTrue(Path(str(prefix) + ".resolved.json").is_file())

    def test_rejects_unsupported_options_and_bindings(self):
        self.assertNotEqual(self.cli("run", CASE, "--backend", "cuda").returncode, 0)
        self.assertNotEqual(self.cli("run", CASE, "--design-output", "none").returncode, 0)
        with tempfile.TemporaryDirectory() as directory:
            case = json.loads(CASE.read_text())
            case["constraints"][0]["case"] = "missing"
            path = Path(directory) / "invalid.json"
            path.write_text(json.dumps(case))
            result = self.cli("validate", path)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("invalid constraint binding", result.stderr)
