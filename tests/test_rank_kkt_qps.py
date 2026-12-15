import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

SCRIPT = Path(__file__).resolve().parents[1] / "tools/rank_kkt_qps.py"


class RankKKTQPsTest(unittest.TestCase):
    def run_trace(self, trace):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "result.json"
            path.write_text(json.dumps({"sand_diagnostics": {"qp_linear_trace": trace}}))
            return subprocess.run([sys.executable, SCRIPT, path, "--top", "3"],
                                  text=True, capture_output=True)

    def test_ranking_and_original_indices(self):
        def entry(iterations):
            return dict(iteration=4, constraint_rows=2, linear_iterations=iterations,
                        regularization_retries=0, schur_low_rank_fallbacks=0,
                        relative_true_residual=1e-8, schur_setup_seconds=0.1,
                        schur_apply_seconds=0.2)
        result = self.run_trace([entry(2), entry(8), entry(8), entry(3)])
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual([line.split()[0] for line in result.stdout.splitlines()[1:]],
                         ["2", "3", "4"])

    def test_missing_and_empty(self):
        for trace in (None, []):
            result = self.run_trace(trace)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("missing or empty", result.stderr)


if __name__ == "__main__":
    unittest.main()
