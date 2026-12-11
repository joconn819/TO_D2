import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

TOOLS = Path(__file__).resolve().parents[1] / "tools"
sys.path.insert(0, str(TOOLS))
from gmsh_mesh import GmshMeshError, inspect_gmsh  # noqa: E402

FIXTURES = Path(__file__).resolve().parent / "fixtures" / "gmsh"


class GmshInspectorTests(unittest.TestCase):
    def test_ascii_v2_square_preserves_named_boundary_and_domain_groups(self):
        mesh = inspect_gmsh(FIXTURES / "square-v2.msh")
        self.assertEqual(mesh["dimension"], 2)
        self.assertEqual(mesh["node_count"], 4)
        self.assertEqual(mesh["element_count"], 5)
        self.assertAlmostEqual(mesh["domain_measure"], 1.0)
        self.assertEqual(mesh["domain_groups"], [
            {"tag": 4, "name": "domain", "element_count": 1}
        ])
        groups = {(item["dimension"], item["name"]): item["element_count"]
                  for item in mesh["physical_groups"]}
        self.assertEqual(groups[(1, "clamp")], 2)
        self.assertEqual(groups[(1, "load")], 1)
        self.assertEqual(groups[(2, "domain")], 1)

    def test_ascii_v4_cube_maps_entity_groups_to_elements(self):
        mesh = inspect_gmsh(FIXTURES / "cube-v4.msh")
        self.assertEqual(mesh["dimension"], 3)
        self.assertEqual(mesh["node_count"], 8)
        self.assertEqual(mesh["element_count"], 3)
        self.assertAlmostEqual(mesh["domain_measure"], 1.0)
        groups = {(item["dimension"], item["name"]): item["element_count"]
                  for item in mesh["physical_groups"]}
        self.assertEqual(groups[(2, "surface")], 1)
        self.assertEqual(groups[(2, "load_face")], 1)
        self.assertEqual(groups[(3, "domain")], 1)

    def test_missing_physical_names_rejects_mesh(self):
        text = (FIXTURES / "square-v2.msh").read_text()
        text = text.replace('$PhysicalNames\n4\n1 1 "clamp"\n1 2 "load"\n'
                            '1 3 "edge"\n2 4 "domain"\n$EndPhysicalNames\n', '')
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "missing-names.msh"
            path.write_text(text)
            with self.assertRaisesRegex(GmshMeshError, "named physical groups"):
                inspect_gmsh(path)

    def test_expected_dimension_and_required_group_checks(self):
        with self.assertRaisesRegex(GmshMeshError, "expected 3"):
            inspect_gmsh(FIXTURES / "square-v2.msh", expected_dimension=3)
        with self.assertRaisesRegex(GmshMeshError, "required physical groups"):
            inspect_gmsh(FIXTURES / "square-v2.msh",
                         required_groups=((1, "heat-source"),))

    def test_file_size_preflight_rejects_before_parsing(self):
        with self.assertRaisesRegex(GmshMeshError, "above the inspection limit"):
            inspect_gmsh(FIXTURES / "square-v2.msh", max_file_bytes=16)

    def test_empty_declared_physical_group_is_rejected(self):
        text = (FIXTURES / "square-v2.msh").read_text()
        text = text.replace('$PhysicalNames\n4\n', '$PhysicalNames\n5\n')
        text = text.replace('2 4 "domain"\n$EndPhysicalNames',
                            '2 4 "domain"\n1 9 "unused"\n$EndPhysicalNames')
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "empty-group.msh"
            path.write_text(text)
            with self.assertRaisesRegex(GmshMeshError, "no mesh elements"):
                inspect_gmsh(path)

    def test_cli_prints_json_summary(self):
        completed = subprocess.run(
            [sys.executable, str(TOOLS / "topd2.py"), "inspect-mesh",
             str(FIXTURES / "square-v2.msh")],
            check=True, capture_output=True, text=True)
        self.assertEqual(json.loads(completed.stdout)["dimension"], 2)


if __name__ == "__main__":
    unittest.main()
