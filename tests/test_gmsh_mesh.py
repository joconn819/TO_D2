import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

TOOLS = Path(__file__).resolve().parents[1] / "tools"
sys.path.insert(0, str(TOOLS))
from gmsh_mesh import (GmshMeshError, inspect_gmsh,
                       inspect_structured_active_quad_grid,
                       inspect_structured_quad_grid)  # noqa: E402

FIXTURES = Path(__file__).resolve().parent / "fixtures" / "gmsh"


class GmshInspectorTests(unittest.TestCase):
    def test_active_quad_grid_accepts_l_bracket_notch_and_checks_exposed_edges(self):
        path = Path(__file__).resolve().parents[1] / "cases" / "meshes" / "l-bracket-20x20.msh"
        with self.assertRaisesRegex(GmshMeshError, "missing cells"):
            inspect_structured_quad_grid(path)
        mesh = inspect_structured_active_quad_grid(path)
        self.assertEqual(mesh["bounding_grid_subdivisions"], [20, 20])
        self.assertEqual(mesh["active_cell_count"], 256)
        self.assertAlmostEqual(mesh["active_domain_measure"], 0.64)
        self.assertIsNone(mesh["cells_yx"][16][16])
        self.assertEqual({group["name"] for group in mesh["boundary_groups"]},
                         {"TopSupport", "InnerLoad", "OtherBoundary"})

        lines = path.read_text(encoding="ascii").splitlines()
        elements_at = lines.index("$Elements")
        element_count = int(lines[elements_at + 1])
        del lines[elements_at + 2]
        lines[elements_at + 1] = str(element_count - 1)
        with tempfile.TemporaryDirectory() as directory:
            missing_boundary = Path(directory) / "missing-boundary.msh"
            missing_boundary.write_text("\n".join(lines) + "\n", encoding="ascii")
            with self.assertRaisesRegex(GmshMeshError, "cover every exposed"):
                inspect_structured_active_quad_grid(missing_boundary)

    def test_structured_quad_grid_maps_v2_and_v4_roles_in_row_major_order(self):
        expected_cells = [
            ["design", "solid", "void"],
            ["void", "design", "solid"],
        ]
        expected_boundaries = [
            {"name": "sink", "tag": 1, "count": 2, "measure": 2.0},
            {"name": "right", "tag": 2, "count": 2, "measure": 2.0},
            {"name": "bottom", "tag": 3, "count": 3, "measure": 3.0},
            {"name": "top", "tag": 4, "count": 3, "measure": 3.0},
        ]
        for filename, version in (("structured-roles-3x2-v2.msh", "2.2"),
                                  ("structured-roles-3x2-v4.msh", "4.1")):
            with self.subTest(version=version):
                grid = inspect_structured_quad_grid(FIXTURES / filename)
                self.assertEqual(grid["gmsh_version"], version)
                self.assertEqual((grid["nx"], grid["ny"]), (3, 2))
                self.assertEqual(grid["origin_xy"], [0.0, 0.0])
                self.assertEqual(grid["spacing_xy"], [1.0, 1.0])
                self.assertEqual(grid["extent_xy"], [3.0, 2.0])
                self.assertEqual(grid["cells_yx"], expected_cells)
                self.assertEqual(grid["boundary_groups"], expected_boundaries)

    def test_structured_quad_grid_accepts_msh_4_0(self):
        text = (FIXTURES / "structured-roles-3x2-v4.msh").read_text()
        text = text.replace("4.1 0 8", "4.0 0 8", 1)
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "structured-roles-3x2-v4.0.msh"
            path.write_text(text)
            self.assertEqual(inspect_structured_quad_grid(path)["gmsh_version"],
                             "4.0")

    def test_structured_quad_grid_rejects_nonuniform_spacing(self):
        text = (FIXTURES / "structured-roles-3x2-v2.msh").read_text()
        text = text.replace("3 2 0 0", "3 2.1 0 0", 1)
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "nonuniform.msh"
            path.write_text(text)
            with self.assertRaisesRegex(GmshMeshError, "uniform x spacing"):
                inspect_structured_quad_grid(path)

    def test_structured_quad_grid_rejects_missing_duplicate_and_ambiguous_cells(self):
        v2 = (FIXTURES / "structured-roles-3x2-v2.msh").read_text()
        duplicate = v2.replace("$Elements\n16\n", "$Elements\n17\n", 1)
        duplicate = duplicate.replace(
            "$EndElements",
            "17 3 2 5 1 1 2 6 5\n$EndElements", 1)
        no_physical = v2.replace(
            "11 3 2 5 1 1 2 6 5", "11 3 0 1 2 6 5", 1)
        missing = v2.replace("$Elements\n16\n", "$Elements\n15\n", 1)
        missing = missing.replace(
            "16 3 2 6 6 7 8 12 11\n", "", 1)

        cases = (
            (duplicate, "duplicate cells"),
            (no_physical, "exactly one named physical group"),
            (missing, "missing cells"),
        )
        with tempfile.TemporaryDirectory() as directory:
            for index, (text, message) in enumerate(cases):
                with self.subTest(case=message):
                    path = Path(directory) / f"bad-{index}.msh"
                    path.write_text(text)
                    with self.assertRaisesRegex(GmshMeshError, message):
                        inspect_structured_quad_grid(path)

    def test_structured_quad_grid_rejects_multiple_domain_physical_tags(self):
        text = (FIXTURES / "structured-roles-3x2-v4.msh").read_text()
        text = text.replace("$PhysicalNames\n7\n", "$PhysicalNames\n8\n", 1)
        text = text.replace(
            '2 7 "void"\n$EndPhysicalNames',
            '2 7 "void"\n2 8 "extra"\n$EndPhysicalNames', 1)
        text = text.replace(
            "1 0 0 0 1 1 0 1 5 4 1 12 4 10",
            "1 0 0 0 1 1 0 2 5 8 4 1 12 4 10", 1)
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "multiple-domain-tags.msh"
            path.write_text(text)
            with self.assertRaisesRegex(GmshMeshError, "exactly one named physical group"):
                inspect_structured_quad_grid(path)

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
