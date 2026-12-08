"""Run the deterministic 2D density-to-solid realization pipeline."""

from dataclasses import dataclass
import json
import math
from pathlib import Path

from boundary_attachments import BoundaryAttachmentResult, add_boundary_attachments
from extrude import (
    TriangulatedSurface,
    extrude_planar_profile,
    validate_closed_surface,
    write_ascii_stl,
)
from realization_profile import PlanarProfile, profile_from_vtu
from record import build_realization_record, write_realization_record


@dataclass(frozen=True)
class RealizationResult:
    profile: PlanarProfile
    attachments: BoundaryAttachmentResult
    surface: TriangulatedSurface
    record: dict
    profile_path: Path
    stl_path: Path
    record_path: Path


def _profile_document(
    profile: PlanarProfile,
    source_run_id: str,
    units: str,
    attachments: tuple,
) -> dict:
    loops = []
    for index, loop in enumerate(profile.loops):
        if len(loop.points) < 4 or loop.points[0] != loop.points[-1]:
            raise ValueError("planar profile contains an open boundary loop")
        loops.append({
            "loop_index": index,
            "is_hole": loop.is_hole,
            "signed_area": loop.signed_area,
            "points": [list(point) for point in loop.points],
        })
    return {
        "schema_version": 1,
        "format": "TO_D2_PLANAR_PROFILE",
        "source_run_id": source_run_id,
        "coordinate_frame": "local_cartesian",
        "units": units,
        "mesh_dimensions": [profile.nx, profile.ny],
        "origin": list(profile.origin),
        "spacing": list(profile.spacing),
        "dimensions": list(profile.dimensions),
        "threshold": profile.threshold,
        "retained_cells": profile.retained_cells,
        "mask": [list(row) for row in profile.mask],
        "area": profile.area,
        "attachments": [
            {
                "name": item.name,
                "kind": item.kind,
                "side": item.side,
                "cells": [list(cell) for cell in item.cells],
            }
            for item in attachments
        ],
        "loops": loops,
    }


def realize_vtu_to_solid(
    density_vtu: str | Path,
    *,
    profile_path: str | Path,
    stl_path: str | Path,
    record_path: str | Path,
    source_run_id: str,
    units: str,
    threshold: float,
    thickness: float,
    attachments,
    physics: str = "elasticity",
) -> RealizationResult:
    """Create a closed profile, watertight STL, and provenance record.

    The input must be a regular structured 2D VTU field. Explicit boundary
    attachments preserve support and load cells. All geometry and record
    values are validated before artifacts are written.
    """
    input_path = Path(density_vtu).resolve()
    output_paths = [Path(profile_path).resolve(), Path(stl_path).resolve(),
                    Path(record_path).resolve()]
    if len(set(output_paths)) != len(output_paths) or input_path in output_paths:
        raise ValueError("density input and realization output paths must be distinct")
    if not math.isfinite(thickness) or thickness <= 0.0:
        raise ValueError("extrusion thickness must be positive and finite")

    if physics not in {"elasticity", "heat"}:
        raise ValueError("realization physics must be elasticity or heat")
    density_profile = profile_from_vtu(input_path, threshold)
    attached = add_boundary_attachments(density_profile, attachments)
    if physics == "heat":
        if (not attached.sink_tags or attached.support_tags or attached.load_tags):
            raise ValueError("heat realization requires sink attachments only")
    elif not attached.support_tags or not attached.load_tags or attached.sink_tags:
        raise ValueError("elasticity realization requires support and load attachments")
    surface = extrude_planar_profile(attached.profile, thickness)
    enclosed_volume = validate_closed_surface(surface)
    expected_volume = attached.profile.area * thickness
    relative_volume_error = abs(enclosed_volume - expected_volume) / expected_volume
    if relative_volume_error > 0.001:
        raise ValueError(
            "STL enclosed volume differs from planar area times thickness by more than 0.1%"
        )

    domain_area = (attached.profile.dimensions[0] *
                   attached.profile.dimensions[1])
    validation_metrics = {
        "watertight": True,
        "consistently_oriented": True,
        "positive_volume": True,
        "volume_relative_error": relative_volume_error,
        "retained_density_cells": density_profile.retained_cells,
        "attachment_added_cells": attached.added_cells,
        "attachment_added_area": attached.added_area,
        "realized_area_fraction": attached.profile.area / domain_area,
        "triangle_count": len(surface.triangles),
        "boundary_loop_count": len(attached.profile.loops),
    }
    if physics == "heat":
        record = {
            "schema_version": 1,
            "format": "TO_D2_HEAT_REALIZATION_2D",
            "analysis_dimension": 2,
            "source_run_id": source_run_id,
            "source_field": "density",
            "units": units,
            "threshold": threshold,
            "threshold_operator": "greater_than_or_equal_to",
            "mesh": {
                "dimensions": [attached.profile.nx, attached.profile.ny],
                "origin": list(attached.profile.origin),
                "spacing": list(attached.profile.spacing),
                "physical_dimensions": list(attached.profile.dimensions),
                "array_order": "mask[y][x]",
            },
            "geometry": {
                "retained_cell_count": attached.profile.retained_cells,
                "threshold_retained_cell_count": density_profile.retained_cells,
                "attachment_added_cell_count": attached.added_cells,
                "area": attached.profile.area,
                "extrusion_thickness": thickness,
                "enclosed_volume": enclosed_volume,
            },
            "sink_tags": list(attached.sink_tags),
            "validation": validation_metrics,
        }
    else:
        record = build_realization_record(
            source_run_id=source_run_id,
            units=units,
            threshold=threshold,
            mesh_dimensions=(attached.profile.nx, attached.profile.ny),
            mesh_spacing=attached.profile.spacing,
            support_tags=attached.support_tags,
            load_tags=attached.load_tags,
            extrusion_thickness=thickness,
            realized_area=attached.profile.area,
            enclosed_volume=enclosed_volume,
            validation_metrics=validation_metrics,
        )
    profile_document = _profile_document(
        attached.profile, source_run_id, units, attached.attachments
    )

    profile_destination, stl_destination, record_destination = output_paths
    for destination in output_paths:
        destination.parent.mkdir(parents=True, exist_ok=True)
    profile_destination.write_text(
        json.dumps(profile_document, indent=2, sort_keys=True, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    write_ascii_stl(surface, stl_destination)
    if physics == "heat":
        record_destination.write_text(
            json.dumps(record, indent=2, sort_keys=True, allow_nan=False) + "\n",
            encoding="utf-8",
        )
    else:
        write_realization_record(record_destination, record)
    return RealizationResult(
        profile=attached.profile,
        attachments=attached,
        surface=surface,
        record=record,
        profile_path=profile_destination,
        stl_path=stl_destination,
        record_path=record_destination,
    )
