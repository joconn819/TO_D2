import json
import sys
import tempfile
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "realization"))

from record import build_realization_record, read_realization_record, write_realization_record


def valid_record_arguments():
    return {
        "source_run_id": "mvp-cantilever-001",
        "units": "mm",
        "threshold": 0.5,
        "mesh_dimensions": (80, 40),
        "mesh_spacing": (0.025, 0.025),
        "support_tags": ("clamp",),
        "load_tags": ("traction",),
        "extrusion_thickness": 0.05,
        "realized_area": 0.41,
        "enclosed_volume": 0.0205,
        "validation_metrics": {
            "watertight": True,
            "connected": True,
            "relative_volume_error": 0.0002,
        },
    }


class RealizationRecordTests(unittest.TestCase):
    def test_builds_versioned_record_with_geometry_and_provenance(self):
        record = build_realization_record(**valid_record_arguments())

        self.assertEqual(record["schema_version"], 1)
        self.assertEqual(record["source_run_id"], "mvp-cantilever-001")
        self.assertEqual(record["mesh"]["dimensions"], [80, 40])
        self.assertEqual(record["mesh"]["spacing"], [0.025, 0.025])
        self.assertEqual(record["boundary_tags"]["supports"], ["clamp"])
        self.assertEqual(record["boundary_tags"]["loads"], ["traction"])
        self.assertEqual(record["geometry"]["area"], 0.41)
        self.assertEqual(record["validation"]["watertight"], True)

    def test_json_round_trip_is_deterministic(self):
        record = build_realization_record(**valid_record_arguments())
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "realization.json"
            write_realization_record(path, record)
            first_bytes = path.read_bytes()
            self.assertEqual(read_realization_record(path), record)
            write_realization_record(path, record)
            self.assertEqual(path.read_bytes(), first_bytes)
            self.assertEqual(json.loads(first_bytes), record)

    def test_rejects_missing_required_text_and_tags(self):
        for key, value in (("source_run_id", "  "), ("units", ""),
                           ("support_tags", ()), ("load_tags", ())):
            with self.subTest(key=key):
                arguments = valid_record_arguments()
                arguments[key] = value
                with self.assertRaisesRegex(ValueError, "source|units|tag"):
                    build_realization_record(**arguments)

    def test_rejects_invalid_mesh_and_geometry_metrics(self):
        invalid_values = (
            ("threshold", 1.1),
            ("mesh_dimensions", (80, 0)),
            ("mesh_spacing", (0.025, float("inf"))),
            ("extrusion_thickness", 0.0),
            ("realized_area", -1.0),
            ("enclosed_volume", float("nan")),
        )
        for key, value in invalid_values:
            with self.subTest(key=key):
                arguments = valid_record_arguments()
                arguments[key] = value
                with self.assertRaises(ValueError):
                    build_realization_record(**arguments)

    def test_rejects_non_json_safe_validation_metrics(self):
        arguments = valid_record_arguments()
        arguments["validation_metrics"] = {"bad_metric": float("nan")}
        with self.assertRaisesRegex(ValueError, "finite|JSON"):
            build_realization_record(**arguments)

    def test_reader_rejects_unsupported_schema_version(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "invalid.json"
            path.write_text('{"schema_version": 2}', encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "schema_version"):
                read_realization_record(path)


if __name__ == "__main__":
    unittest.main()
