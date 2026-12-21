import math
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "benchmarks"))
try:
    import numpy as np
    from l_bracket_threshold_limits import check_geometry, connected_mask, search
except ModuleNotFoundError as error:
    if error.name not in ("numpy", "scipy"):
        raise
    search = None


@unittest.skipIf(search is None, "NumPy and SciPy required")
class ThresholdSearchTests(unittest.TestCase):
    def test_tied_bridge_and_missing_cells(self):
        values = np.array([[.1, .5, .5, .1], [np.nan, .5, .5, np.nan]])
        anchors = np.zeros_like(values, dtype=bool)
        anchors[0, [0, 3]] = True
        report = search(values, anchors, .8)
        self.assertEqual(report["maximum_connected_threshold"], .5)
        self.assertEqual(report["minimum_anchored_cells"], 6)
        self.assertEqual(report["budget_cells"], 4)
        self.assertEqual(report["status"], "connected_component_exceeds_budget")
        anchors[1, 0] = True
        with self.assertRaises(ValueError):
            search(values, anchors, .8)

    def test_island_removal_depends_on_dimension(self):
        values = np.array([[.1, .9, .1], [.1, .1, .1], [.1, .9, .1]])
        anchors = np.zeros_like(values, dtype=bool)
        anchors[0, [0, 2]] = True
        self.assertEqual(search(values, anchors, .4)["status"],
                         "no_valid_geometry_within_budget")
        result = search(values[..., None], anchors[..., None], .4)
        self.assertEqual(result["status"], "geometry_feasible")
        self.assertEqual(result["retained_cells"], 3)

    def test_search_matches_exhaustive_thresholds(self):
        rng = np.random.default_rng(703)
        for shape in ((5, 4), (4, 4, 2)):
            anchors = np.zeros(shape, dtype=bool)
            anchors[0, 0] = anchors[-1, -1] = True
            for _ in range(20):
                values = rng.integers(1, 11, size=shape) / 10.
                fraction = float(rng.choice([.5, .8, 1.]))
                valid = []
                for threshold in sorted(set(values.ravel()) | {1.}):
                    component = connected_mask(values, anchors, threshold)
                    if component is None:
                        continue
                    raw = values >= threshold
                    kept = raw | anchors if values.ndim == 2 else component
                    if kept.sum() > math.floor(fraction * values.size):
                        continue
                    try:
                        check_geometry(raw, kept)
                    except ValueError:
                        continue
                    valid.append((threshold, int(kept.sum())))
                result = search(values, anchors, fraction)
                self.assertEqual(result["status"] == "geometry_feasible", bool(valid))
                if valid:
                    self.assertEqual((result["threshold"], result["retained_cells"]), valid[0])


if __name__ == "__main__":
    unittest.main()
