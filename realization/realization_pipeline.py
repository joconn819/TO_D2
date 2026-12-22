"""Run the deterministic 2D density-to-solid realization pipeline."""

from dataclasses import dataclass
import json
import math
from pathlib import Path

from boundary_attachments import BoundaryAttachmentResult, add_boundary_attachments
from density_input import DensityGrid2D, read_vtu_density
from gmsh_density_grid import (
    add_gmsh_boundary_attachments,
    gmsh_density_grid,
)
from extrude import (
    TriangulatedSurface,
    extrude_planar_profile,
    validate_closed_surface,
    write_ascii_stl,
)
from realization_profile import PlanarProfile, extract_profile, profile_from_vtu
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


@dataclass(frozen=True)
class MBBRealizationResult:
    profile: PlanarProfile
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
                **({"physical_group": item.physical_group}
                   if hasattr(item, "physical_group")
                   else {"side": item.side}),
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
    input_path = (None if isinstance(density_vtu, DensityGrid2D)
                  else Path(density_vtu).resolve())
    output_paths = [Path(profile_path).resolve(), Path(stl_path).resolve(),
                    Path(record_path).resolve()]
    if len(set(output_paths)) != len(output_paths) or input_path in output_paths:
        raise ValueError("density input and realization output paths must be distinct")
    if not math.isfinite(thickness) or thickness <= 0.0:
        raise ValueError("extrusion thickness must be positive and finite")

    if physics not in {"elasticity", "heat"}:
        raise ValueError("realization physics must be elasticity or heat")
    density_profile = (extract_profile(density_vtu, threshold) if input_path is None
                       else profile_from_vtu(input_path, threshold))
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


def realize_gmsh_active_density_to_solid(
    mesh: dict,
    active_cell_centers,
    active_cell_densities,
    *,
    clamp_group: str,
    load_group: str,
    profile_path: str | Path,
    stl_path: str | Path,
    record_path: str | Path,
    source_run_id: str,
    units: str,
    threshold: float,
    thickness: float,
) -> RealizationResult:
    """Realize imported active-cell densities on their true sparse mesh domain."""
    output_paths = [Path(profile_path).resolve(), Path(stl_path).resolve(),
                    Path(record_path).resolve()]
    if len(set(output_paths)) != len(output_paths):
        raise ValueError("realization output paths must be distinct")
    if (not math.isfinite(thickness) or thickness <= 0.0 or
            not math.isfinite(threshold) or not 0.0 <= threshold <= 1.0):
        raise ValueError("realization thickness and threshold are invalid")

    active_field = gmsh_density_grid(
        mesh, active_cell_centers, active_cell_densities,
        clamp_group=clamp_group, load_group=load_group,
    )
    density_profile = extract_profile(
        active_field.grid, threshold, require_single_component=False
    )
    attached = add_gmsh_boundary_attachments(active_field, threshold)
    if not attached.support_tags or not attached.load_tags or attached.sink_tags:
        raise ValueError(
            "Gmsh elasticity realization requires named support and load groups"
        )
    if mesh.get("gmsh_design_roles"):
        roles = mesh["domain_role_codes_yx"]
        for x, y in active_field.active_cell_coordinates:
            code = roles[y*mesh["nx"]+x]
            if code and bool(attached.profile.mask[y][x]) != (code == 1):
                raise ValueError("Gmsh realization changed a fixed solid or keep-out cell")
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
        "active_mesh_cell_count": mesh["active_cell_count"],
        "active_domain_area": mesh["active_domain_measure"],
        "threshold_retained_cell_count": density_profile.retained_cells,
        "attachment_added_cells": attached.added_cells,
        "attachment_added_area": attached.added_area,
        "realized_area_fraction": attached.profile.area / domain_area,
        "triangle_count": len(surface.triangles),
        "boundary_loop_count": len(attached.profile.loops),
        "notch_cells_preserved_as_void": True,
    }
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


def _mbb_connected_mask(grid: DensityGrid2D, threshold: float):
    """Threshold a half-MBB field, retain its endpoint-connected part, drop islands."""
    nx, ny = grid.nx, grid.ny
    if (nx < 2 or ny < 2 or
            not all(math.isfinite(v) for v in grid.origin) or
            not all(math.isfinite(v) and v > 0 for v in grid.dimensions) or
            not all(math.isclose(n*h, length, rel_tol=1e-10)
                    for n, h, length in zip((nx, ny), grid.spacing, grid.dimensions))):
        raise ValueError("half-MBB realization requires a uniform rectangular grid")
    mask = [[int(value >= threshold) for value in row] for row in grid.density]
    threshold_cells = sum(sum(row) for row in mask)
    added_corner_cells = 0
    for x, y in ((0, 0), (nx - 1, ny - 1)):
        if not mask[y][x]:
            mask[y][x] = 1
            added_corner_cells += 1

    pending = [(0, 0)]
    connected = {(0, 0)}
    while pending:
        x, y = pending.pop()
        for next_x, next_y in (
            (x - 1, y), (x + 1, y), (x, y - 1), (x, y + 1)
        ):
            if (0 <= next_x < nx and 0 <= next_y < ny and
                    mask[next_y][next_x] and
                    (next_x, next_y) not in connected):
                connected.add((next_x, next_y))
                pending.append((next_x, next_y))
    if (nx - 1, ny - 1) not in connected:
        raise ValueError(
            "thresholded half-MBB topology does not connect the load and roller corners"
        )

    removed_island_cells = 0
    for y, row in enumerate(mask):
        for x, value in enumerate(row):
            if value and (x, y) not in connected:
                mask[y][x] = 0
                removed_island_cells += 1

    added_manifold_cells = 0
    while True:
        repaired = False
        for y in range(ny - 1):
            for x in range(nx - 1):
                lower_left = mask[y][x]
                lower_right = mask[y][x + 1]
                upper_left = mask[y + 1][x]
                upper_right = mask[y + 1][x + 1]
                if (lower_left == upper_right and
                        lower_right == upper_left and
                        lower_left != lower_right):
                    if lower_left:
                        void_cells = (
                            (x + 1, y, grid.density[y][x + 1]),
                            (x, y + 1, grid.density[y + 1][x]),
                        )
                    else:
                        void_cells = (
                            (x, y, grid.density[y][x]),
                            (x + 1, y + 1, grid.density[y + 1][x + 1]),
                        )
                    repair_x, repair_y, _ = max(
                        void_cells, key=lambda cell: (cell[2], -cell[1], -cell[0])
                    )
                    mask[repair_y][repair_x] = 1
                    added_manifold_cells += 1
                    repaired = True
                    break
            if repaired:
                break
        if not repaired:
            break
    return (mask, threshold_cells, added_corner_cells, removed_island_cells,
            added_manifold_cells)


def realize_vtu_to_mbb_solid(
    density_vtu: str | Path,
    *,
    profile_path: str | Path,
    stl_path: str | Path,
    record_path: str | Path,
    source_run_id: str,
    units: str,
    threshold: float,
    thickness: float,
    point_force: float = -1.0,
) -> MBBRealizationResult:
    """Create a connected half-MBB planar profile, STL, and tagged BC record."""
    input_path = (None if isinstance(density_vtu, DensityGrid2D)
                  else Path(density_vtu).resolve())
    output_paths = [Path(profile_path).resolve(), Path(stl_path).resolve(),
                    Path(record_path).resolve()]
    if len(set(output_paths)) != len(output_paths) or input_path in output_paths:
        raise ValueError("density input and realization output paths must be distinct")
    if (not math.isfinite(threshold) or not 0.0 <= threshold <= 1.0 or
            not math.isfinite(thickness) or thickness <= 0.0 or
            not math.isfinite(point_force) or point_force >= 0.0):
        raise ValueError("invalid half-MBB threshold, thickness, or point force")

    grid = density_vtu if input_path is None else read_vtu_density(input_path)
    (mask, threshold_cells, added_corner_cells, removed_island_cells,
     added_manifold_cells) = _mbb_connected_mask(grid, threshold)
    binary_grid = DensityGrid2D(
        nx=grid.nx,
        ny=grid.ny,
        origin=grid.origin,
        spacing=grid.spacing,
        dimensions=grid.dimensions,
        density=tuple(tuple(float(value) for value in row) for row in mask),
    )
    profile = extract_profile(binary_grid, 0.5)
    surface = extrude_planar_profile(profile, thickness)
    enclosed_volume = validate_closed_surface(surface)
    expected_volume = profile.area * thickness
    relative_volume_error = abs(enclosed_volume - expected_volume) / expected_volume
    if relative_volume_error > 0.001:
        raise ValueError(
            "half-MBB STL volume differs from profile volume by more than 0.1%"
        )

    validation = {
        "watertight": True,
        "consistently_oriented": True,
        "positive_volume": True,
        "volume_relative_error": relative_volume_error,
        "threshold_cells": threshold_cells,
        "corner_attachment_cells_added": added_corner_cells,
        "disconnected_island_cells_removed": removed_island_cells,
        "point_contact_repair_cells_added": added_manifold_cells,
        "retained_cells": profile.retained_cells,
        "realized_volume_fraction": profile.retained_cells / (profile.nx * profile.ny),
        "single_edge_connected_component": True,
        "lower_left_load_corner_retained": bool(profile.mask[0][0]),
        "upper_right_roller_corner_retained": bool(profile.mask[-1][-1]),
        "triangle_count": len(surface.triangles),
        "boundary_loop_count": len(profile.loops),
    }
    record = build_realization_record(
        source_run_id=source_run_id,
        units=units,
        threshold=threshold,
        mesh_dimensions=(profile.nx, profile.ny),
        mesh_spacing=profile.spacing,
        support_tags=("left_edge_horizontal_support",
                      "upper_right_vertical_roller"),
        load_tags=("lower_left_vertical_point_load",),
        extrusion_thickness=thickness,
        realized_area=profile.area,
        enclosed_volume=enclosed_volume,
        validation_metrics=validation,
    )
    record["mesh"].update(origin=list(grid.origin),
                          physical_dimensions=list(grid.dimensions))
    boundary_conditions = {
        "left_edge_horizontal_support": {"component": "x", "value": 0.0},
        "lower_left_point_load": {"component": "y", "value": point_force},
        "upper_right_vertical_roller": {"component": "y", "value": 0.0},
    }
    record.update({
        "format": "TO_D2_MBB_REALIZATION_2D",
        "source_field": "density",
        "threshold_operator": "greater_than_or_equal_to",
        "boundary_conditions": boundary_conditions,
    })
    profile_document = _profile_document(profile, source_run_id, units, ())
    profile_document["format"] = "TO_D2_MBB_PLANAR_PROFILE"
    profile_document["boundary_conditions"] = boundary_conditions

    for destination in output_paths:
        destination.parent.mkdir(parents=True, exist_ok=True)
    profile_destination, stl_destination, record_destination = output_paths
    profile_destination.write_text(
        json.dumps(profile_document, indent=2, sort_keys=True, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    write_ascii_stl(surface, stl_destination)
    write_realization_record(record_destination, record)
    return MBBRealizationResult(
        profile=profile,
        surface=surface,
        record=record,
        profile_path=profile_destination,
        stl_path=stl_destination,
        record_path=record_destination,
    )


def _mbb_full_connected_mask(grid: DensityGrid2D, threshold: float):
    """Threshold a full-domain MBB adaptation and preserve its three anchors."""
    nx, ny = grid.nx, grid.ny
    if (nx < 2 or nx % 2 or ny < 2 or
            not math.isclose(grid.origin[0], 0.0, abs_tol=1e-12) or
            not math.isclose(grid.origin[1], 0.0, abs_tol=1e-12) or
            not math.isclose(grid.dimensions[0], 3.0, rel_tol=1e-12) or
            not math.isclose(grid.dimensions[1], 1.0, rel_tol=1e-12)):
        raise ValueError(
            "full-domain MBB realization requires an even-x canonical 3 by 1 domain"
        )
    mask = [[int(value >= threshold) for value in row] for row in grid.density]
    threshold_cells = sum(sum(row) for row in mask)
    load_cells = ((nx // 2 - 1, ny - 1), (nx // 2, ny - 1))
    anchors = ((0, 0), (nx - 1, 0), *load_cells)
    added_attachment_cells = 0
    for x, y in anchors:
        if not mask[y][x]:
            mask[y][x] = 1
            added_attachment_cells += 1

    pending = [(0, 0)]
    connected = {(0, 0)}
    while pending:
        x, y = pending.pop()
        for next_x, next_y in (
            (x - 1, y), (x + 1, y), (x, y - 1), (x, y + 1)
        ):
            if (0 <= next_x < nx and 0 <= next_y < ny and
                    mask[next_y][next_x] and (next_x, next_y) not in connected):
                connected.add((next_x, next_y))
                pending.append((next_x, next_y))
    if any(anchor not in connected for anchor in anchors):
        raise ValueError(
            "thresholded full-domain MBB topology does not connect all load and support anchors"
        )

    removed_island_cells = 0
    for y, row in enumerate(mask):
        for x, value in enumerate(row):
            if value and (x, y) not in connected:
                mask[y][x] = 0
                removed_island_cells += 1

    added_manifold_cells = 0
    while True:
        repaired = False
        for y in range(ny - 1):
            for x in range(nx - 1):
                lower_left, lower_right = mask[y][x], mask[y][x + 1]
                upper_left, upper_right = mask[y + 1][x], mask[y + 1][x + 1]
                if (lower_left == upper_right and lower_right == upper_left and
                        lower_left != lower_right):
                    if lower_left:
                        void_cells = ((x + 1, y), (x, y + 1))
                    else:
                        void_cells = ((x, y), (x + 1, y + 1))
                    repair_x, repair_y = max(
                        void_cells,
                        key=lambda cell: (grid.density[cell[1]][cell[0]],
                                          -cell[1], -cell[0]),
                    )
                    mask[repair_y][repair_x] = 1
                    added_manifold_cells += 1
                    repaired = True
                    break
            if repaired:
                break
        if not repaired:
            break
    return (mask, threshold_cells, added_attachment_cells,
            removed_island_cells, added_manifold_cells)


def realize_vtu_to_mbb_full_solid(
    density_vtu: str | Path,
    *,
    profile_path: str | Path,
    stl_path: str | Path,
    record_path: str | Path,
    source_run_id: str,
    units: str,
    threshold: float,
    thickness: float,
    point_force: float = -1.0,
) -> MBBRealizationResult:
    """Create a whole-cell STL for the full-domain MBB-style adaptation."""
    input_path = (None if isinstance(density_vtu, DensityGrid2D)
                  else Path(density_vtu).resolve())
    output_paths = [Path(profile_path).resolve(), Path(stl_path).resolve(),
                    Path(record_path).resolve()]
    if len(set(output_paths)) != len(output_paths) or input_path in output_paths:
        raise ValueError("density input and realization output paths must be distinct")
    if (not math.isfinite(threshold) or not 0.0 <= threshold <= 1.0 or
            not math.isfinite(thickness) or thickness <= 0.0 or
            not math.isfinite(point_force) or point_force >= 0.0):
        raise ValueError("invalid full-domain MBB threshold, thickness, or point force")

    grid = density_vtu if input_path is None else read_vtu_density(input_path)
    (mask, threshold_cells, added_attachment_cells, removed_island_cells,
     added_manifold_cells) = _mbb_full_connected_mask(grid, threshold)
    binary_grid = DensityGrid2D(
        nx=grid.nx,
        ny=grid.ny,
        origin=grid.origin,
        spacing=grid.spacing,
        dimensions=grid.dimensions,
        density=tuple(tuple(float(value) for value in row) for row in mask),
    )
    profile = extract_profile(binary_grid, 0.5)
    surface = extrude_planar_profile(profile, thickness)
    enclosed_volume = validate_closed_surface(surface)
    expected_volume = profile.area * thickness
    relative_volume_error = abs(enclosed_volume - expected_volume) / expected_volume
    if relative_volume_error > 0.001:
        raise ValueError(
            "full-domain MBB STL volume differs from profile volume by more than 0.1%"
        )

    nx, ny = profile.nx, profile.ny
    center_load_retained = bool(profile.mask[-1][nx // 2 - 1] and
                                profile.mask[-1][nx // 2])
    validation = {
        "watertight": True,
        "consistently_oriented": True,
        "positive_volume": True,
        "volume_relative_error": relative_volume_error,
        "threshold_cells": threshold_cells,
        "attachment_cells_added": added_attachment_cells,
        "disconnected_island_cells_removed": removed_island_cells,
        "point_contact_repair_cells_added": added_manifold_cells,
        "retained_cells": profile.retained_cells,
        "realized_volume_fraction": profile.retained_cells / (nx * ny),
        "single_edge_connected_component": True,
        "lower_left_pin_retained": bool(profile.mask[0][0]),
        "lower_right_roller_retained": bool(profile.mask[0][-1]),
        "upper_center_load_patch_retained": center_load_retained,
        "triangle_count": len(surface.triangles),
        "boundary_loop_count": len(profile.loops),
    }
    record = build_realization_record(
        source_run_id=source_run_id,
        units=units,
        threshold=threshold,
        mesh_dimensions=(nx, ny),
        mesh_spacing=profile.spacing,
        support_tags=("lower_left_pin", "lower_right_vertical_roller"),
        load_tags=("upper_center_downward_point_load",),
        extrusion_thickness=thickness,
        realized_area=profile.area,
        enclosed_volume=enclosed_volume,
        validation_metrics=validation,
    )
    boundary_conditions = {
        "lower_left_pin": {"components": ["x", "y"], "value": 0.0},
        "lower_right_vertical_roller": {"component": "y", "value": 0.0},
        "upper_center_downward_point_load": {
            "component": "y", "value": point_force,
        },
    }
    record.update({
        "format": "TO_D2_MBB_FULL_ADAPTATION_REALIZATION_2D",
        "source_field": "density",
        "threshold_operator": "greater_than_or_equal_to",
        "boundary_conditions": boundary_conditions,
    })
    profile_document = _profile_document(profile, source_run_id, units, ())
    profile_document["format"] = "TO_D2_MBB_FULL_ADAPTATION_PLANAR_PROFILE"
    profile_document["boundary_conditions"] = boundary_conditions

    for destination in output_paths:
        destination.parent.mkdir(parents=True, exist_ok=True)
    profile_destination, stl_destination, record_destination = output_paths
    profile_destination.write_text(
        json.dumps(profile_document, indent=2, sort_keys=True, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    write_ascii_stl(surface, stl_destination)
    write_realization_record(record_destination, record)
    return MBBRealizationResult(
        profile=profile,
        surface=surface,
        record=record,
        profile_path=profile_destination,
        stl_path=stl_destination,
        record_path=record_destination,
    )
