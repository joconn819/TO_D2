import sys
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "tools"), str(ROOT / "realization")]

from gmsh_mesh import inspect_structured_active_quad_grid  # noqa: E402
from gmsh_density_grid import (  # noqa: E402
    add_gmsh_boundary_attachments,
    gmsh_density_grid,
)


class GmshDensityGridTests(unittest.TestCase):
    def l_bracket_inputs(self):
        mesh_path = ROOT / "cases" / "meshes" / "l-bracket-20x20.msh"
        inspected = inspect_structured_active_quad_grid(mesh_path)
        nx, ny = inspected["bounding_grid_subdivisions"]
        spacing_x, spacing_y = inspected["spacing_xy"]
        active_cells = [
            (x, y)
            for y, row in enumerate(inspected["cells_yx"])
            for x, group in enumerate(row)
            if group is not None
        ]
        # The reverse order deliberately differs from the mesh's row-major
        # element order. Center/density pairs remain in explicit active-index
        # order and must be mapped spatially, not by array position alone.
        active_cells.reverse()
        clamp_cells = [(x, ny - 1) for x in range(8)]
        load_cells = [(nx - 1, 7)]
        omitted = set(clamp_cells + load_cells)
        centers = [
            (inspected["origin_xy"][0] + (x + 0.5) * spacing_x,
             inspected["origin_xy"][1] + (y + 0.5) * spacing_y)
            for x, y in active_cells
        ]
        densities = [0.0 if cell in omitted else 0.9 for cell in active_cells]
        resolved_mesh = {
            "effective_subdivisions": [nx, ny],
            "origin": list(inspected["origin_xy"]),
            "cell_spacing": list(inspected["spacing_xy"]),
            "active_cell_count": inspected["active_cell_count"],
            "active_cells_xy": [list(cell) for cell in active_cells[::-1]],
            "gmsh_boundary_groups": [
                {"name": "TopSupport", "active_cells_xy": clamp_cells},
                {"name": "InnerLoad", "active_cells_xy": load_cells},
            ],
        }
        return resolved_mesh, centers, densities

    def test_maps_active_index_centers_to_notched_grid_and_restores_tags(self):
        mesh, centers, densities = self.l_bracket_inputs()
        result = gmsh_density_grid(
            mesh, centers, densities,
            clamp_group="TopSupport", load_group="InnerLoad",
        )

        self.assertEqual(result.grid.nx, 20)
        self.assertEqual(result.grid.ny, 20)
        self.assertEqual(len(result.active_cell_coordinates), 256)
        self.assertEqual(result.grid.density[19][0], 0.0)
        self.assertEqual(result.grid.density[7][19], 0.0)
        self.assertEqual(result.grid.density[0][0], 0.9)
        self.assertTrue(all(
            result.grid.density[y][x] == 0.0
            for y in range(8, 20) for x in range(8, 20)
        ))

        attached = add_gmsh_boundary_attachments(result, threshold=0.5)
        self.assertEqual(attached.added_cells, 9)
        self.assertEqual(attached.profile.retained_cells, 256)
        self.assertAlmostEqual(attached.profile.area, 0.64)
        self.assertEqual(attached.support_tags, ("TopSupport",))
        self.assertEqual(attached.load_tags, ("InnerLoad",))
        self.assertTrue(all(
            attached.profile.mask[y][x] == 0
            for y in range(8, 20) for x in range(8, 20)
        ))
        self.assertEqual(
            set(attached.attachments[0].cells),
            {(x, 19) for x in range(8)},
        )
        self.assertEqual(attached.attachments[1].cells, ((19, 7),))

    def test_rejects_misaligned_or_duplicate_active_cell_centers(self):
        mesh, centers, densities = self.l_bracket_inputs()
        centers[0] = (centers[0][0] + 0.001, centers[0][1])
        with self.assertRaisesRegex(ValueError, "does not match a grid cell center"):
            gmsh_density_grid(
                mesh, centers, densities,
                clamp_group="TopSupport", load_group="InnerLoad",
            )

        mesh, centers, densities = self.l_bracket_inputs()
        centers[1] = centers[0]
        with self.assertRaisesRegex(ValueError, "multiple active cells"):
            gmsh_density_grid(
                mesh, centers, densities,
                clamp_group="TopSupport", load_group="InnerLoad",
            )


if __name__ == "__main__":
    unittest.main()
