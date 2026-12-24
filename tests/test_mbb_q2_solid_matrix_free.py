import json
from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "benchmarks"))
from mbb_q2_solid_matrix_free import PROFILE, solve


class MbbQ2SolidMatrixFreeTests(unittest.TestCase):
    def test_archived_ladder_matches_direct_and_equilibrium(self):
        archive = ROOT / "docs/assets/data/mbb-q2-matrix-free-solid-20261224"
        native = ROOT / "docs/assets/data/mbb-threshold-solid-60x20"
        paths = [
            next((native / "q1-design-q2-solid").glob("*.reanalysis.json")),
            next((native / "q1-design-q2-refined-solid").glob("*.reanalysis.json")),
            native / "q1-design-q2-level2-solid/reanalysis.json",
            ROOT / "docs/assets/data/mbb-q2-level3-probe-20261216/reanalysis.json",
        ]
        results = [json.loads((archive / f"level-{i}.json").read_text()) for i in range(5)]
        for result, path in zip(results, paths):
            direct = json.loads(path.read_text())
            self.assertEqual(result["active_dofs"], direct["dofs"])
            self.assertLess(abs(result["compliance"]/direct["compliance"]-1), 2e-9)
        for result in results:
            self.assertLess(result["relative_free_residual"], 1e-8)
            self.assertLess(result["relative_vertical_force_imbalance"], 1e-7)
        self.assertGreater(results[4]["compliance"], results[3]["compliance"])

    def test_matches_archived_direct_solve(self):
        profile = json.loads(PROFILE.read_text())
        direct_path, = (PROFILE.parents[1] / "q1-design-q2-solid").glob("*.reanalysis.json")
        direct = json.loads(direct_path.read_text())
        result = solve(profile, 0)
        self.assertEqual(result["active_dofs"], direct["dofs"])
        self.assertAlmostEqual(result["compliance"], direct["compliance"], places=6)
        self.assertLess(result["relative_free_residual"], 1e-8)

    def test_rejects_invalid_profile(self):
        profile = json.loads(PROFILE.read_text())
        profile["mesh_dimensions"] = [20, 60]
        with self.assertRaises(ValueError):
            solve(profile, 0)


if __name__ == "__main__":
    unittest.main()
