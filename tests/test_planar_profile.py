import sys
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "realization"))

from planar_profile import trace_boundary_loops


class PlanarBoundaryLoopTests(unittest.TestCase):
    def test_rectangle_is_one_closed_positive_area_loop(self):
        loops = trace_boundary_loops([[1, 1, 1], [1, 1, 1]])

        self.assertEqual(len(loops), 1)
        loop = loops[0]
        self.assertEqual(loop.points[0], loop.points[-1])
        self.assertEqual(loop.signed_area, 6.0)
        self.assertFalse(loop.is_hole)

    def test_profile_with_hole_has_oppositely_oriented_loops(self):
        loops = trace_boundary_loops([
            [1, 1, 1],
            [1, 0, 1],
            [1, 1, 1],
        ])

        self.assertEqual(len(loops), 2)
        self.assertEqual(sorted(loop.signed_area for loop in loops), [-1.0, 9.0])
        self.assertEqual(sum(loop.is_hole for loop in loops), 1)
        self.assertTrue(all(loop.points[0] == loop.points[-1] for loop in loops))

    def test_edge_disconnected_islands_are_rejected(self):
        with self.assertRaisesRegex(ValueError, "edge-connected"):
            trace_boundary_loops([[1, 0, 1]])

    def test_point_contact_is_rejected_even_when_islands_are_allowed(self):
        with self.assertRaisesRegex(ValueError, "point contact"):
            trace_boundary_loops([[1, 0], [0, 1]], require_single_component=False)

    def test_rejects_empty_or_ragged_masks(self):
        with self.assertRaisesRegex(ValueError, "at least one occupied"):
            trace_boundary_loops([[0, 0]])
        with self.assertRaisesRegex(ValueError, "rectangular"):
            trace_boundary_loops([[1, 0], [1]])


if __name__ == "__main__":
    unittest.main()
