import sys
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "realization"))

from boundary_attachments_3d import (  # noqa: E402
    BoundaryAttachment3D,
    add_voxel_boundary_attachments,
)
from density_grid_3d import DensityGrid3D  # noqa: E402


class BoundaryAttachments3DTests(unittest.TestCase):
    def grid(self, nx=3, ny=5, nz=4):
        return DensityGrid3D(
            nx, ny, nz,
            (0.0, 0.0, 0.0),
            (1.0 / nx, 1.0 / ny, 1.0 / nz),
            (1.0, 1.0, 1.0),
            tuple(tuple(tuple(0.0 for _ in range(nx)) for _ in range(ny))
                  for _ in range(nz)),
        )

    @staticmethod
    def patch(name, kind, face, first_axis, first_range,
              second_axis, second_range):
        return BoundaryAttachment3D(
            name, kind, face,
            {first_axis: first_range, second_axis: second_range},
        )

    def test_centered_x_max_patch_uses_positive_area_intersections(self):
        grid = self.grid(nx=3, ny=5, nz=4)
        original = [[[0] * grid.nx for _ in range(grid.ny)]
                    for _ in range(grid.nz)]
        original[1][2][2] = 1
        result = add_voxel_boundary_attachments(
            grid,
            original,
            (self.patch("tip-load", "load", "x_max", "y", (0.4, 0.6),
                        "z", (0.3, 0.7)),),
        )

        selection = result.attachments[0]
        self.assertEqual(selection.cells, ((2, 2, 1), (2, 2, 2)))
        self.assertEqual(selection.added_cells, 1)
        self.assertEqual(result.added_cells, 1)
        self.assertEqual(result.load_tags, ("tip-load",))
        self.assertEqual(result.support_tags, ())
        self.assertEqual(result.mask[1][2][2], 1)
        self.assertEqual(result.mask[2][2][2], 1)
        self.assertEqual(original[2][2][2], 0)

    def test_full_support_face_reports_all_cells_per_tag(self):
        grid = self.grid(nx=2, ny=3, nz=2)
        result = add_voxel_boundary_attachments(
            grid,
            [[[0] * grid.nx for _ in range(grid.ny)] for _ in range(grid.nz)],
            (self.patch("clamp", "support", "x_min", "y", (0.0, 1.0),
                        "z", (0.0, 1.0)),),
        )
        expected = tuple((0, y, z) for y in range(3) for z in range(2))
        self.assertEqual(result.attachments[0].cells, expected)
        self.assertEqual(result.attachments[0].added_cells, 6)
        self.assertEqual(result.added_cells, 6)
        self.assertEqual(result.support_tags, ("clamp",))

    def test_full_sink_face_is_preserved_and_tagged(self):
        grid = self.grid(nx=2, ny=3, nz=2)
        result = add_voxel_boundary_attachments(
            grid,
            [[[0] * grid.nx for _ in range(grid.ny)] for _ in range(grid.nz)],
            (self.patch("cold-sink", "sink", "x_min", "y", (0.0, 1.0),
                        "z", (0.0, 1.0)),),
        )
        self.assertEqual(len(result.attachments[0].cells), 6)
        self.assertEqual(result.attachments[0].added_cells, 6)
        self.assertEqual(result.sink_tags, ("cold-sink",))

    def test_all_six_faces_map_to_the_declared_boundary(self):
        grid = self.grid(nx=2, ny=3, nz=4)
        faces = (
            ("x_min", "y", "z", (0, 0, 0)),
            ("x_max", "y", "z", (1, 0, 0)),
            ("y_min", "x", "z", (0, 0, 0)),
            ("y_max", "x", "z", (0, 2, 0)),
            ("z_min", "x", "y", (0, 0, 0)),
            ("z_max", "x", "y", (0, 0, 3)),
        )
        for index, (face, axis_a, axis_b, expected_cell) in enumerate(faces):
            with self.subTest(face=face):
                attachment = self.patch(
                    f"tag-{index}", "load", face, axis_a, (0.0, 0.01),
                    axis_b, (0.0, 0.01),
                )
                result = add_voxel_boundary_attachments(
                    grid,
                    [[[0] * grid.nx for _ in range(grid.ny)]
                     for _ in range(grid.nz)],
                    (attachment,),
                )
                self.assertEqual(result.attachments[0].cells, (expected_cell,))

    def test_narrow_in_cell_patch_retains_intersected_voxel_without_fallback(self):
        grid = self.grid(nx=1, ny=1, nz=1)
        result = add_voxel_boundary_attachments(
            grid, [[[0]]],
            (self.patch("point-patch", "load", "x_max", "y", (0.9, 0.99),
                        "z", (0.01, 0.02)),),
        )
        self.assertEqual(result.attachments[0].cells, ((0, 0, 0),))
        self.assertEqual(result.added_cells, 1)

    def test_patch_crossing_cell_boundaries_retains_each_intersected_voxel(self):
        grid = self.grid(nx=2, ny=4, nz=4)
        result = add_voxel_boundary_attachments(
            grid,
            [[[0] * grid.nx for _ in range(grid.ny)] for _ in range(grid.nz)],
            (self.patch("narrow-patch", "load", "x_max", "y", (0.49, 0.51),
                        "z", (0.49, 0.51)),),
        )
        self.assertEqual(
            result.attachments[0].cells,
            ((1, 1, 1), (1, 1, 2), (1, 2, 1), (1, 2, 2)),
        )

    def test_non_cell_aligned_patch_scales_with_positive_area_overlap(self):
        patch = self.patch("load", "load", "x_max", "y", (0.3, 0.55),
                           "z", (0.1, 0.3))
        coarse = add_voxel_boundary_attachments(
            self.grid(nx=1, ny=4, nz=4),
            [[[0] for _ in range(4)] for _ in range(4)], (patch,),
        )
        fine = add_voxel_boundary_attachments(
            self.grid(nx=1, ny=8, nz=8),
            [[[0] for _ in range(8)] for _ in range(8)], (patch,),
        )
        self.assertEqual(len(coarse.attachments[0].cells), 4)
        self.assertEqual(len(fine.attachments[0].cells), 9)
        self.assertEqual(
            coarse.attachments[0].cells,
            ((0, 1, 0), (0, 1, 1), (0, 2, 0), (0, 2, 1)),
        )
        self.assertEqual(
            fine.attachments[0].cells,
            tuple((0, y, z) for y in (2, 3, 4) for z in (0, 1, 2)),
        )

    def test_zero_area_edge_contacts_are_excluded(self):
        grid = self.grid(nx=1, ny=4, nz=4)
        result = add_voxel_boundary_attachments(
            grid, [[[0] for _ in range(4)] for _ in range(4)],
            (self.patch("edge-load", "load", "x_max", "y", (0.5, 0.75),
                        "z", (0.25, 0.5)),),
        )
        self.assertEqual(result.attachments[0].cells, ((0, 2, 1),))


    def test_sink_patch_preserves_cell_center_selection(self):
        grid = self.grid(nx=1, ny=4, nz=4)
        result = add_voxel_boundary_attachments(
            grid, [[[0] for _ in range(4)] for _ in range(4)],
            (self.patch("sink", "sink", "x_max", "y", (0.3, 0.55),
                        "z", (0.1, 0.3)),),
        )
        self.assertEqual(result.attachments[0].cells, ((0, 1, 0),))

    def test_sink_patch_preserves_nearest_cell_fallback_and_tie(self):
        grid = self.grid(nx=1, ny=4, nz=4)
        result = add_voxel_boundary_attachments(
            grid, [[[0] for _ in range(4)] for _ in range(4)],
            (self.patch("narrow-sink", "sink", "x_max", "y", (0.49, 0.51),
                        "z", (0.49, 0.51)),),
        )
        self.assertEqual(result.attachments[0].cells, ((0, 2, 2),))

    def test_retained_cells_are_counted_per_attachment_without_double_counting(self):
        grid = self.grid(nx=2, ny=2, nz=2)
        mask = [[[1] * grid.nx for _ in range(grid.ny)]
                for _ in range(grid.nz)]
        result = add_voxel_boundary_attachments(
            grid, mask,
            (self.patch("left", "support", "x_min", "y", (0, 1),
                        "z", (0, 1)),),
        )
        self.assertEqual(result.attachments[0].added_cells, 0)
        self.assertEqual(result.added_cells, 0)
        self.assertEqual(sum(sum(sum(row) for row in plane)
                             for plane in result.mask), 8)

    def test_rejects_bad_face_ranges_and_kinds(self):
        grid = self.grid()
        mask = [[[0] * grid.nx for _ in range(grid.ny)] for _ in range(grid.nz)]
        invalid = (
            BoundaryAttachment3D("tag", "load", "right", {"y": (0, 1), "z": (0, 1)}),
            BoundaryAttachment3D("tag", "force", "x_min", {"y": (0, 1), "z": (0, 1)}),
            BoundaryAttachment3D("tag", "load", "x_min", {"y": (0, 1)}),
            BoundaryAttachment3D("tag", "load", "x_min", {"y": (0.5, 0.5), "z": (0, 1)}),
            BoundaryAttachment3D("tag", "load", "x_min", {"y": (-0.1, 0.5), "z": (0, 1)}),
            BoundaryAttachment3D("tag", [], "x_min", {"y": (0, 1), "z": (0, 1)}),
            BoundaryAttachment3D("tag", "load", [], {"y": (0, 1), "z": (0, 1)}),
        )
        for attachment in invalid:
            with self.subTest(attachment=attachment):
                with self.assertRaises(ValueError):
                    add_voxel_boundary_attachments(grid, mask, (attachment,))

    def test_rejects_duplicate_names_overlaps_and_invalid_masks(self):
        grid = self.grid(nx=2, ny=2, nz=2)
        empty = [[[0] * grid.nx for _ in range(grid.ny)] for _ in range(grid.nz)]
        full_face = (0.0, 1.0)
        first = self.patch("same", "support", "x_min", "y", full_face,
                           "z", full_face)
        duplicate = self.patch("same", "load", "x_max", "y", full_face,
                               "z", full_face)
        with self.assertRaisesRegex(ValueError, "unique"):
            add_voxel_boundary_attachments(grid, empty, (first, duplicate))
        same_face = self.patch("overlap", "load", "x_min", "y", full_face,
                               "z", full_face)
        with self.assertRaisesRegex(ValueError, "overlap"):
            add_voxel_boundary_attachments(grid, empty, (first, same_face))
        with self.assertRaisesRegex(ValueError, "shape"):
            add_voxel_boundary_attachments(grid, [[[0]]], (first,))
        bad_mask = [[list(row) for row in plane] for plane in empty]
        bad_mask[0][0][0] = 0.5
        with self.assertRaisesRegex(ValueError, "binary mask"):
            add_voxel_boundary_attachments(grid, bad_mask, (first,))


if __name__ == "__main__":
    unittest.main()
