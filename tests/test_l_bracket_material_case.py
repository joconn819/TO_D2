import json
from pathlib import Path
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
from case_config import CaseConfigError, load_case


class BracketMaterialCaseTests(unittest.TestCase):
    def test_named_groups_resolve(self):
        case = load_case(ROOT / "cases/l-bracket-20x20-regional-materials.json")
        materials = case["mesh"]["gmsh_elastic_materials"]
        self.assertEqual([m["physical_id"] for m in materials], [4, 5])
        self.assertEqual([m["poisson_ratio"] for m in materials], [.30, .20])

    def test_regional_realization_is_enabled(self):
        case = load_case(ROOT / "cases/l-bracket-40x40-regional-realization.json")
        self.assertTrue(case["realization"]["enabled"])
        self.assertEqual(
            [m["young_modulus"] for m in case["mesh"]["gmsh_elastic_materials"]],
            [77e9, 63e9])

    def test_unknown_group_and_invalid_poisson_are_rejected(self):
        original = json.loads((ROOT / "cases/l-bracket-20x20-regional-materials.json").read_text())
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            (root / "meshes").symlink_to(ROOT / "cases/meshes", target_is_directory=True)
            path = root / "case.json"
            for table in ({"Missing": {"young_modulus": 1., "poisson_ratio": .2}},
                          {"Foot": {"young_modulus": 1., "poisson_ratio": .5}}):
                with self.subTest(table=table):
                    path.write_text(json.dumps(dict(original, material_table=table)))
                    with self.assertRaises(CaseConfigError):
                        load_case(path)


if __name__ == "__main__":
    unittest.main()
