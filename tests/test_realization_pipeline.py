import json
import sys
import tempfile
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
sys.path.insert(0, str(ROOT / "realization"))
sys.path.insert(0, str(ROOT / "tests"))

from boundary_attachments import BoundaryAttachment
from extrude import validate_closed_surface
from gmsh_mesh import inspect_structured_active_quad_grid
from realization_pipeline import (
    realize_gmsh_active_density_to_solid,
    realize_vtu_to_mbb_full_solid,
    realize_vtu_to_mbb_solid,
    realize_vtu_to_solid,
)
from record import read_realization_record
from test_density_input import write_fixture, write_float32_regular_grid_fixture


class RealizationPipelineTests(unittest.TestCase):
    def test_gmsh_l_bracket_realization_preserves_notch_and_named_attachments(self):
        mesh_info = inspect_structured_active_quad_grid(
            ROOT / "cases/meshes/l-bracket-20x20.msh"
        )
        nx, ny = mesh_info["bounding_grid_subdivisions"]
        dx, dy = mesh_info["spacing_xy"]
        origin_x, origin_y = mesh_info["origin_xy"]
        active_cells = [
            (x, y)
            for y, row in enumerate(mesh_info["cells_yx"])
            for x, group in enumerate(row) if group is not None
        ]
        active_cells.reverse()
        centers = [
            (origin_x + (x + 0.5) * dx, origin_y + (y + 0.5) * dy)
            for x, y in active_cells
        ]
        densities = [1.0] * len(active_cells)
        resolved_mesh = {
            "effective_subdivisions": [nx, ny],
            "origin": [origin_x, origin_y],
            "cell_spacing": [dx, dy],
            "active_cell_count": mesh_info["active_cell_count"],
            "active_cells_xy": [
                [x, y] for y, row in enumerate(mesh_info["cells_yx"])
                for x, group in enumerate(row) if group is not None
            ],
            "active_domain_measure": mesh_info["active_domain_measure"],
            "gmsh_boundary_groups": mesh_info["boundary_groups"],
        }

        with tempfile.TemporaryDirectory() as directory:
            temporary = Path(directory)
            result = realize_gmsh_active_density_to_solid(
                resolved_mesh, centers, densities,
                clamp_group="TopSupport", load_group="InnerLoad",
                profile_path=temporary / "l-bracket.profile.json",
                stl_path=temporary / "l-bracket.stl",
                record_path=temporary / "l-bracket.realization.json",
                source_run_id="l-bracket-topology-test",
                units="m", threshold=0.5, thickness=0.05,
            )
            self.assertEqual(result.profile.retained_cells, 256)
            self.assertAlmostEqual(result.profile.area, 0.64)
            self.assertEqual(result.profile.mask[19][19], 0)
            self.assertEqual(result.attachments.support_tags, ("TopSupport",))
            self.assertEqual(result.attachments.load_tags, ("InnerLoad",))
            self.assertAlmostEqual(
                validate_closed_surface(result.surface), 0.64 * 0.05
            )
            record = read_realization_record(result.record_path)
            self.assertTrue(record["validation"]["notch_cells_preserved_as_void"])
            self.assertEqual(record["boundary_tags"]["supports"], ["TopSupport"])
            self.assertEqual(record["boundary_tags"]["loads"], ["InnerLoad"])
            profile = json.loads(result.profile_path.read_text())
            self.assertEqual(
                {item["physical_group"] for item in profile["attachments"]},
                {"TopSupport", "InnerLoad"},
            )

    def test_full_mbb_realization_preserves_three_anchor_zones(self):
        with tempfile.TemporaryDirectory() as directory:
            temporary = Path(directory)
            density_path = write_float32_regular_grid_fixture(
                temporary / "full-mbb.vtu", nx=12, ny=4,
                width=3.0, height=1.0,
                cell_densities=[[1.0] * 12 for _ in range(4)],
            )
            result = realize_vtu_to_mbb_full_solid(
                density_path,
                profile_path=temporary / "full-mbb.profile.json",
                stl_path=temporary / "full-mbb.stl",
                record_path=temporary / "full-mbb.realization.json",
                source_run_id="mbb-full-smoke",
                units="m",
                threshold=0.5,
                thickness=0.05,
                point_force=-1.0,
            )
            profile = json.loads(result.profile_path.read_text())
            record = read_realization_record(result.record_path)
            stl_exists = result.stl_path.is_file()

        self.assertEqual(result.profile.retained_cells, 48)
        self.assertAlmostEqual(
            validate_closed_surface(result.surface), 3.0 * 1.0 * 0.05
        )
        self.assertEqual(
            profile["format"], "TO_D2_MBB_FULL_ADAPTATION_PLANAR_PROFILE"
        )
        self.assertEqual(
            record["boundary_tags"]["supports"],
            ["lower_left_pin", "lower_right_vertical_roller"],
        )
        self.assertEqual(
            record["boundary_tags"]["loads"],
            ["upper_center_downward_point_load"],
        )
        self.assertTrue(record["validation"]["lower_left_pin_retained"])
        self.assertTrue(record["validation"]["lower_right_roller_retained"])
        self.assertTrue(record["validation"]["upper_center_load_patch_retained"])
        self.assertTrue(stl_exists)

    def test_half_mbb_realization_preserves_corner_conditions_and_removes_islands(self):
        density_path = (
            ROOT / "docs/assets/data/mbb-optimized-q1-q2-60x20/q1/density.vtu"
        )
        with tempfile.TemporaryDirectory() as directory:
            temporary = Path(directory)
            result = realize_vtu_to_mbb_solid(
                density_path,
                profile_path=temporary / "mbb.profile.json",
                stl_path=temporary / "mbb.stl",
                record_path=temporary / "mbb.realization.json",
                source_run_id="mbb-q1-60x20",
                units="m",
                threshold=0.5,
                thickness=0.05,
                point_force=-1.0,
            )
            profile = json.loads(result.profile_path.read_text())
            record = read_realization_record(result.record_path)
            stl_exists = result.stl_path.is_file()

        self.assertEqual(result.profile.retained_cells, 606)
        self.assertTrue(result.profile.mask[0][0])
        self.assertTrue(result.profile.mask[-1][-1])
        self.assertAlmostEqual(
            validate_closed_surface(result.surface), 0.505 * 3.0 * 0.05
        )
        self.assertEqual(profile["format"], "TO_D2_MBB_PLANAR_PROFILE")
        self.assertTrue(profile["boundary_conditions"]["lower_left_point_load"])
        self.assertEqual(record["format"], "TO_D2_MBB_REALIZATION_2D")
        self.assertEqual(record["validation"]["threshold_cells"], 609)
        self.assertEqual(record["validation"]["disconnected_island_cells_removed"], 4)
        self.assertEqual(record["validation"]["point_contact_repair_cells_added"], 1)
        self.assertEqual(record["validation"]["retained_cells"], 606)
        self.assertTrue(stl_exists)

    def test_replaying_saved_density_field_recreates_identical_artifacts(self):
        with tempfile.TemporaryDirectory() as directory:
            temporary = Path(directory)
            density_path = write_fixture(temporary / "density.vtu")
            attachments = (
                BoundaryAttachment("clamp-left", "support", "left", ((0, 0),)),
                BoundaryAttachment("traction-right", "load", "right", ((1, 0),)),
            )
            output_sets = []
            for run_name in ("first", "replay"):
                output_dir = temporary / run_name
                result = realize_vtu_to_solid(
                    density_path,
                    profile_path=output_dir / "part.profile.json",
                    stl_path=output_dir / "part.stl",
                    record_path=output_dir / "part.realization.json",
                    source_run_id="saved-density-run",
                    units="m",
                    threshold=0.75,
                    thickness=0.05,
                    attachments=attachments,
                )
                output_sets.append((
                    result.profile_path.read_bytes(),
                    result.stl_path.read_bytes(),
                    result.record_path.read_bytes(),
                ))

        self.assertEqual(output_sets[0], output_sets[1])

    def test_reads_attaches_extrudes_validates_and_writes_recorded_solid(self):
        with tempfile.TemporaryDirectory() as directory:
            temporary = Path(directory)
            density_path = write_fixture(temporary / "density.vtu")
            profile_path = temporary / "solid" / "part.profile.json"
            stl_path = temporary / "solid" / "part.stl"
            record_path = temporary / "solid" / "part.realization.json"
            result = realize_vtu_to_solid(
                density_path,
                profile_path=profile_path,
                stl_path=stl_path,
                record_path=record_path,
                source_run_id="cantilever-run-001",
                units="m",
                threshold=0.75,
                thickness=0.05,
                attachments=(
                    BoundaryAttachment("clamp-left", "support", "left", ((0, 0),)),
                    BoundaryAttachment("traction-right", "load", "right", ((1, 0),)),
                ),
            )

            self.assertEqual(result.profile.mask, ((1, 1),))
            self.assertEqual(result.profile.retained_cells, 2)
            self.assertEqual(result.attachments.added_cells, 1)
            self.assertAlmostEqual(result.profile.area, 2.0)
            self.assertAlmostEqual(validate_closed_surface(result.surface), 0.1)
            self.assertTrue(stl_path.exists())
            profile_geojson = json.loads(profile_path.read_text(encoding="utf-8"))
            self.assertEqual(profile_geojson["format"], "TO_D2_PLANAR_PROFILE")
            self.assertEqual(profile_geojson["coordinate_frame"], "local_cartesian")
            self.assertEqual(profile_geojson["units"], "m")
            self.assertEqual(profile_geojson["mask"], [[1, 1]])
            self.assertEqual(profile_geojson["attachments"], [
                {"name": "clamp-left", "kind": "support", "side": "left",
                 "cells": [[0, 0]]},
                {"name": "traction-right", "kind": "load", "side": "right",
                 "cells": [[1, 0]]},
            ])
            self.assertEqual(len(profile_geojson["loops"]), 1)
            coordinates = profile_geojson["loops"][0]["points"]
            self.assertEqual(coordinates[0], coordinates[-1])
            self.assertEqual(stl_path.read_text().count("facet normal"),
                             len(result.surface.triangles))
            record = read_realization_record(record_path)
            self.assertEqual(record["source_run_id"], "cantilever-run-001")
            self.assertEqual(record["boundary_tags"]["supports"], ["clamp-left"])
            self.assertEqual(record["boundary_tags"]["loads"], ["traction-right"])
            self.assertEqual(record["mesh"]["dimensions"], [2, 1])
            self.assertEqual(record["mesh"]["spacing"], [1.0, 1.0])
            self.assertEqual(record["geometry"]["area"], 2.0)
            self.assertAlmostEqual(record["geometry"]["enclosed_volume"], 0.1)
            self.assertTrue(record["validation"]["watertight"])
            self.assertAlmostEqual(record["validation"]["volume_relative_error"], 0.0)

    def test_requires_support_and_load_attachments_before_writing(self):
        with tempfile.TemporaryDirectory() as directory:
            temporary = Path(directory)
            density_path = write_fixture(temporary / "density.vtu")
            stl_path = temporary / "part.stl"
            with self.assertRaisesRegex(ValueError, "support and load"):
                realize_vtu_to_solid(
                    density_path,
                    profile_path=temporary / "part.profile.json",
                    stl_path=stl_path,
                    record_path=temporary / "part.json",
                    source_run_id="run",
                    units="m",
                    threshold=0.5,
                    thickness=0.05,
                    attachments=(BoundaryAttachment(
                        "clamp", "support", "left", ((0, 0),)
                    ),),
                )
            self.assertFalse(stl_path.exists())

    def test_rejects_invalid_extrusion_before_creating_artifacts(self):
        with tempfile.TemporaryDirectory() as directory:
            temporary = Path(directory)
            density_path = write_fixture(temporary / "density.vtu")
            stl_path = temporary / "part.stl"
            with self.assertRaisesRegex(ValueError, "thickness"):
                realize_vtu_to_solid(
                    density_path,
                    profile_path=temporary / "part.profile.json",
                    stl_path=stl_path,
                    record_path=temporary / "part.json",
                    source_run_id="run",
                    units="m",
                    threshold=0.5,
                    thickness=0.0,
                    attachments=(
                        BoundaryAttachment("clamp", "support", "left", ((0, 0),)),
                        BoundaryAttachment("load", "load", "right", ((1, 0),)),
                    ),
                )
            self.assertFalse(stl_path.exists())


if __name__ == "__main__":
    unittest.main()
