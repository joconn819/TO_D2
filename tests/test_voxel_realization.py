import json
import sys
import tempfile
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "realization"))
sys.path.insert(0, str(ROOT / "tests"))

from extrude import read_ascii_stl, validate_closed_surface  # noqa: E402
from test_voxel_surface import write_ascii_hex_vtu  # noqa: E402
from voxel_realization import (  # noqa: E402
    read_voxel_realization_record,
    realize_vtu_to_voxel_solid,
)


class VoxelRealizationTests(unittest.TestCase):
    def test_writes_reproducible_stl_and_three_dimensional_record(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            density_path = write_ascii_hex_vtu(
                root / "density.vtu", [1.0, 0.25], nx=2
            )
            outputs = []
            for run_name in ("first", "replay"):
                destination = root / run_name
                result = realize_vtu_to_voxel_solid(
                    density_path,
                    stl_path=destination / "solid.stl",
                    record_path=destination / "solid.realization.json",
                    mask_path=destination / "solid.mask.bin",
                    source_run_id="box-reference-001",
                    units="mm",
                    threshold=0.5,
                )
                outputs.append((result.stl_path.read_bytes(),
                                result.record_path.read_bytes()))

            self.assertEqual(outputs[0], outputs[1])
            record = read_voxel_realization_record(
                root / "first" / "solid.realization.json"
            )
            self.assertEqual(record["format"], "TO_D2_VOXEL_REALIZATION")
            self.assertEqual(record["source_run_id"], "box-reference-001")
            self.assertEqual(record["units"], "mm")
            self.assertEqual(record["threshold_operator"], "greater_than_or_equal_to")
            self.assertEqual(record["mesh"]["dimensions"], [2, 1, 1])
            self.assertEqual(record["mesh"]["origin"], [0.0, 0.0, 0.0])
            self.assertEqual(record["mesh"]["spacing"], [1.0, 1.0, 1.0])
            self.assertEqual(record["mesh"]["physical_dimensions"], [2.0, 1.0, 1.0])
            self.assertEqual(record["geometry"]["retained_voxel_count"], 1)
            self.assertEqual(record["geometry"]["boundary_triangle_count"], 12)
            self.assertEqual(record["mask_artifact"]["file"], "solid.mask.bin")
            self.assertEqual((root / "first" / "solid.mask.bin").read_bytes(),
                             bytes((1, 0)))
            self.assertAlmostEqual(record["geometry"]["enclosed_volume"], 1.0)
            self.assertAlmostEqual(record["geometry"]["surface_area"], 6.0)
            self.assertEqual(record["validation"]["volume_relative_error"], 0.0)
            stl_surface = read_ascii_stl(root / "first" / "solid.stl")
            self.assertAlmostEqual(validate_closed_surface(stl_surface), 1.0)

    def test_record_reader_rejects_corrupt_mask_sidecar(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            density_path = write_ascii_hex_vtu(root / "density.vtu", [1.0], nx=1)
            realize_vtu_to_voxel_solid(
                density_path,
                stl_path=root / "solid.stl",
                record_path=root / "solid.realization.json",
                mask_path=root / "solid.mask.bin",
                source_run_id="mask-check",
                units="m",
            )
            self.assertEqual(
                read_voxel_realization_record(root / "solid.realization.json")
                ["mask_artifact"]["byte_count"], 1
            )
            (root / "solid.mask.bin").write_bytes(b"\x00")
            with self.assertRaisesRegex(ValueError, "does not match"):
                read_voxel_realization_record(root / "solid.realization.json")

    def test_physical_origin_and_anisotropic_cell_spacing_are_preserved(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            density_path = write_ascii_hex_vtu(root / "density.vtu", [1.0], nx=1)
            # Rewrite the synthetic VTU coordinates into a non-unit physical box.
            content = density_path.read_text(encoding="utf-8")
            content = content.replace(
                "0 0 0 1 0 0 1 1 0 0 1 0 0 0 1 1 0 1 1 1 1 0 1 1",
                "4 -2 1.5 4.5 -2 1.5 4.5 0 1.5 4 0 1.5 "
                "4 -2 4.5 4.5 -2 4.5 4.5 0 4.5 4 0 4.5",
            )
            density_path.write_text(content, encoding="utf-8")
            result = realize_vtu_to_voxel_solid(
                density_path,
                stl_path=root / "solid.stl",
                record_path=root / "solid.json",
                source_run_id="scaled-cell",
                units="m",
            )
            self.assertEqual(result.record["mesh"]["origin"], [4.0, -2.0, 1.5])
            self.assertEqual(result.record["mesh"]["spacing"], [0.5, 2.0, 3.0])
            self.assertEqual(result.record["mesh"]["physical_dimensions"], [0.5, 2.0, 3.0])
            self.assertAlmostEqual(result.record["geometry"]["enclosed_volume"], 3.0)
            self.assertAlmostEqual(result.record["geometry"]["surface_area"], 17.0)

    def test_invalid_threshold_fails_before_creating_any_output(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            density_path = write_ascii_hex_vtu(root / "density.vtu", [1.0], nx=1)
            output = root / "not-created" / "solid.stl"
            record = root / "not-created" / "solid.json"
            with self.assertRaisesRegex(ValueError, "threshold"):
                realize_vtu_to_voxel_solid(
                    density_path,
                    stl_path=output,
                    record_path=record,
                    source_run_id="invalid-threshold",
                    units="m",
                    threshold=1.1,
                )
            self.assertFalse(output.exists())
            self.assertFalse(record.exists())
            self.assertFalse(output.parent.exists())

    def test_nonmanifold_thresholded_design_fails_before_writing(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            density_path = write_ascii_hex_vtu(
                root / "density.vtu", [1.0, 0.0, 0.0, 1.0], nx=2, ny=2
            )
            output = root / "not-created" / "solid.stl"
            record = root / "not-created" / "solid.json"
            with self.assertRaisesRegex(ValueError, "non-manifold"):
                realize_vtu_to_voxel_solid(
                    density_path,
                    stl_path=output,
                    record_path=record,
                    source_run_id="edge-contact",
                    units="m",
                )
            self.assertFalse(output.exists())
            self.assertFalse(record.exists())
            self.assertFalse(output.parent.exists())

    def test_rejects_output_path_collisions(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            density_path = write_ascii_hex_vtu(root / "density.vtu", [1.0], nx=1)
            with self.assertRaisesRegex(ValueError, "must be distinct"):
                realize_vtu_to_voxel_solid(
                    density_path,
                    stl_path=root / "same.out",
                    record_path=root / "same.out",
                    source_run_id="collision",
                    units="m",
                )
            self.assertEqual(list(root.iterdir()), [density_path])


if __name__ == "__main__":
    unittest.main()
