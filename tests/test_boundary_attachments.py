import sys
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "realization"))
from density_input import DensityGrid2D
from realization_profile import extract_profile
from boundary_attachments import (
    BoundaryAttachment,
    add_boundary_attachments,
)


def cantilever_fixture():
    densities = (
        (0.0, 0.0, 0.0, 0.0, 0.0),
        (0.0, 1.0, 1.0, 1.0, 0.0),
        (0.0, 0.0, 0.0, 0.0, 0.0),
    )
    grid = DensityGrid2D(
        nx=5, ny=3, origin=(0.0, 0.0), spacing=(0.4, 0.25),
        dimensions=(2.0, 0.75), density=densities,
    )
    return extract_profile(grid, 0.5)


class BoundaryAttachmentTests(unittest.TestCase):
    def test_adds_explicit_support_and_load_strips_and_reports_area(self):
        profile = cantilever_fixture()
        result = add_boundary_attachments(profile, [
            BoundaryAttachment("clamp", "support", "left", ((0, 1),)),
            BoundaryAttachment("traction", "load", "right", ((4, 1),)),
        ])

        self.assertEqual(result.profile.mask[1], (1, 1, 1, 1, 1))
        self.assertEqual(result.added_cells, 2)
        self.assertAlmostEqual(result.added_area, 0.2)
        self.assertAlmostEqual(result.profile.area, profile.area + 0.2)
        self.assertEqual(result.support_tags, ("clamp",))
        self.assertEqual(result.load_tags, ("traction",))

    def test_attachment_is_idempotent_when_boundary_cell_is_already_solid(self):
        attachment = BoundaryAttachment("clamp", "support", "left", ((0, 1),))
        first = add_boundary_attachments(cantilever_fixture(), [attachment])
        result = add_boundary_attachments(first.profile, [attachment])
        self.assertEqual(result.added_cells, 0)
        self.assertEqual(result.added_area, 0.0)

    def test_rejects_cells_that_do_not_lie_on_the_named_boundary(self):
        with self.assertRaisesRegex(ValueError, "boundary"):
            add_boundary_attachments(cantilever_fixture(), [
                BoundaryAttachment("clamp", "support", "left", ((2, 1),)),
            ])

    def test_rejects_attachment_that_creates_a_disconnected_component(self):
        with self.assertRaisesRegex(ValueError, "connected|component"):
            add_boundary_attachments(cantilever_fixture(), [
                BoundaryAttachment("unused", "load", "right", ((4, 0),)),
            ])

    def test_rejects_invalid_tags_and_out_of_bounds_cells(self):
        invalid = (
            BoundaryAttachment("", "support", "left", ((0, 1),)),
            BoundaryAttachment("tag", "force", "left", ((0, 1),)),
            BoundaryAttachment("tag", "support", "left", ((0, 3),)),
            BoundaryAttachment("tag", "support", "north", ((0, 1),)),
        )
        for attachment in invalid:
            with self.subTest(attachment=attachment):
                with self.assertRaises(ValueError):
                    add_boundary_attachments(cantilever_fixture(), [attachment])


if __name__ == "__main__":
    unittest.main()
