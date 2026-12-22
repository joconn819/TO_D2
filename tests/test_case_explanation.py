import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
from case_config import load_case
from case_explanation import explain_model


class ExplanationTests(unittest.TestCase):
    def test_generated_heat(self):
        case = load_case(ROOT / "cases/templates/heat-volume-to-sink-2d.json")
        report = explain_model(case)
        self.assertEqual(report["selected"]["operator"], "matrix_free_portable")
        self.assertEqual(report["selected"]["effective_subdivisions"], [40, 20])
        self.assertIn("normalized", report["conventions"]["load_and_response"])
        self.assertIn("does not convert", report["conventions"]["units"])

    def test_box_bounds_and_face_tags(self):
        heat = load_case(ROOT / "cases/heat-volume-to-sink-geometry-3d.json")
        geometry = explain_model(heat)["physical_geometry"]
        self.assertEqual(geometry["bounds"], {"x": [-1.25, 1.75],
                         "y": [2.5, 4.], "z": [.375, 1.125]})
        sink = geometry["loads"][0]["sinks"][0]
        self.assertEqual(sink["requested_ranges"], {"y": [2.5, 3.25], "z": [.5625, .9375]})
        self.assertEqual(sink["face_cell_indices_inclusive"], {"y": [0, 1], "z": [1, 2]})
        heat["load"]["sink_patch_3d"]["ranges"]["y"] = [.48, .49]
        sink = explain_model(heat)["physical_geometry"]["loads"][0]["sinks"][0]
        self.assertEqual(sink["face_cell_indices_inclusive"]["y"], [1, 1])
        beam = load_case(ROOT / "cases/elasticity-cantilever-geometry-3d.json")
        tags = explain_model(beam)["physical_geometry"]["loads"][0]
        self.assertEqual((tags["clamp_x"], tags["traction_x"]), (-1.25, 1.75))
        self.assertAlmostEqual(tags["traction_ranges"]["y"][0], 2.8375)

    def test_half_mbb_and_centered_sink_tags(self):
        beam = load_case(ROOT / "cases/mbb-half-geometry-2d.json")
        report = explain_model(beam)
        self.assertEqual(report["selected"]["kinematics"], "plane_stress")
        self.assertEqual(report["physical_geometry"]["boundary_conditions"], {
            "horizontal_support_x": -1.25, "point_load": [-1.25, 2.5],
            "vertical_roller": [2.75, 4.]})
        heat = load_case(ROOT / "cases/heat-center-sink-geometry-2d.json")
        sink = explain_model(heat)["physical_geometry"]["loads"][0]["sinks"][0]
        self.assertEqual(sink, {"x": -1.25, "requested_ranges": {"y": [3.25, 3.75]},
                                "face_cell_indices_inclusive": {"y": [3, 4]}})

    def test_regions_and_elasticity(self):
        case = load_case(ROOT / "cases/heat-domain-regions-2d.json")
        report = explain_model(case)
        self.assertIn("fixed solid", report["conventions"]["volume_fraction"])
        self.assertEqual(len(report["selected"]["domain_regions"]), 2)
        case = load_case(ROOT / "cases/templates/elasticity-cantilever-2d.json")
        self.assertEqual(explain_model(case)["selected"]["kinematics"], "plane_strain")


if __name__ == "__main__":
    unittest.main()
