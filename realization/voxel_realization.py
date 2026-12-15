"""Standalone 3D density-to-voxel-STL realization and provenance record."""

from dataclasses import dataclass
import hashlib
import json
import math
import os
from pathlib import Path
import tempfile

from boundary_attachments_3d import BoundaryAttachment3D, add_voxel_boundary_attachments
from density_grid_3d import DensityGrid3D, read_vtu_density_3d, threshold_mask
from extrude import TriangulatedSurface, validate_closed_surface, write_ascii_stl
from voxel_surface import extract_voxel_surface


VOXEL_REALIZATION_SCHEMA_VERSION = 1
VOXEL_REALIZATION_FORMAT = "TO_D2_VOXEL_REALIZATION"


@dataclass(frozen=True)
class VoxelRealizationResult:
    """Validated thresholded solid surface, metrics, and saved artifacts."""

    surface: TriangulatedSurface
    record: dict
    stl_path: Path
    record_path: Path
    mask_path: Path | None


def _nonempty_text(value, name):
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"{name} must be a non-empty string")
    return value.strip()


def _surface_area(surface):
    total = 0.0
    for triangle in surface.triangles:
        a, b, c = (surface.vertices[index] for index in triangle)
        ab = (b[0] - a[0], b[1] - a[1], b[2] - a[2])
        ac = (c[0] - a[0], c[1] - a[1], c[2] - a[2])
        cross = (ab[1] * ac[2] - ab[2] * ac[1],
                 ab[2] * ac[0] - ab[0] * ac[2],
                 ab[0] * ac[1] - ab[1] * ac[0])
        total += 0.5 * math.sqrt(sum(value * value for value in cross))
    return total


def _face_connected_component_count(mask):
    remaining = {
        (x, y, z)
        for z, plane in enumerate(mask)
        for y, row in enumerate(plane)
        for x, occupied in enumerate(row)
        if occupied
    }
    components = 0
    while remaining:
        components += 1
        seed = remaining.pop()
        stack = [seed]
        while stack:
            x, y, z = stack.pop()
            for neighbor in ((x - 1, y, z), (x + 1, y, z),
                             (x, y - 1, z), (x, y + 1, z),
                             (x, y, z - 1), (x, y, z + 1)):
                if neighbor in remaining:
                    remaining.remove(neighbor)
                    stack.append(neighbor)
    return components


def _build_record(*, grid, threshold, source_run_id, units, surface,
                  retained_voxels, threshold_retained_voxels,
                  attachment_result, enclosed_volume, mask_artifact):
    expected_volume = (retained_voxels * grid.spacing[0] * grid.spacing[1] *
                       grid.spacing[2])
    relative_volume_error = abs(enclosed_volume - expected_volume) / expected_volume
    return _validate_voxel_record({
        "schema_version": VOXEL_REALIZATION_SCHEMA_VERSION,
        "format": VOXEL_REALIZATION_FORMAT,
        "source_run_id": source_run_id,
        "source_field": "density",
        "units": units,
        "method": "thresholded_grid_aligned_voxel_boundary",
        "threshold": threshold,
        "threshold_operator": "greater_than_or_equal_to",
        "mesh": {
            "dimensions": [grid.nx, grid.ny, grid.nz],
            "origin": list(grid.origin),
            "spacing": list(grid.spacing),
            "physical_dimensions": list(grid.dimensions),
            "array_order": "density[z][y][x]",
        },
        "geometry": {
            "retained_voxel_count": retained_voxels,
            "threshold_retained_voxel_count": threshold_retained_voxels,
            "attachment_added_voxel_count": (
                0 if attachment_result is None else attachment_result.added_cells
            ),
            "boundary_triangle_count": len(surface.triangles),
            "surface_area": _surface_area(surface),
            "enclosed_volume": enclosed_volume,
        },
        "attachments": [] if attachment_result is None else [
            {
                "name": item.name,
                "kind": item.kind,
                "face": item.face,
                "cells": [list(cell) for cell in item.cells],
                "added_cells": item.added_cells,
            }
            for item in attachment_result.attachments
        ],
        "mask_artifact": mask_artifact,
        "validation": {
            "watertight": True,
            "consistently_oriented": True,
            "vertex_manifold": True,
            "positive_volume": enclosed_volume > 0.0,
            "volume_relative_error": relative_volume_error,
            "thresholded_cells_equal_surface_volume": relative_volume_error <= 1e-10,
        },
    })


def _validate_voxel_record(record):
    """Validate the standalone native-3D record contract."""
    if (not isinstance(record, dict) or
            type(record.get("schema_version")) is not int or
            record["schema_version"] != VOXEL_REALIZATION_SCHEMA_VERSION or
            record.get("format") != VOXEL_REALIZATION_FORMAT):
        raise ValueError("unsupported voxel realization record format")
    required = {"source_run_id", "units", "threshold", "mesh", "geometry", "validation"}
    if not required.issubset(record):
        raise ValueError("voxel realization record is missing required fields")
    _nonempty_text(record["source_run_id"], "source_run_id")
    _nonempty_text(record["units"], "units")

    def number(value, name, *, positive=False):
        if (isinstance(value, bool) or not isinstance(value, (int, float)) or
                not math.isfinite(value) or (positive and value <= 0.0)):
            qualifier = "positive and finite" if positive else "finite"
            raise ValueError(f"{name} must be {qualifier}")
        return float(value)

    threshold = number(record["threshold"], "threshold")
    if not 0.0 <= threshold <= 1.0:
        raise ValueError("threshold must be in [0, 1]")

    mesh = record["mesh"]
    if not isinstance(mesh, dict):
        raise ValueError("voxel realization mesh must be an object")
    dimensions = mesh.get("dimensions")
    if (not isinstance(dimensions, list) or len(dimensions) != 3 or
            any(type(value) is not int or value <= 0 for value in dimensions)):
        raise ValueError("mesh dimensions must be three positive integers")
    for field in ("origin", "spacing", "physical_dimensions"):
        values = mesh.get(field)
        if not isinstance(values, list) or len(values) != 3:
            raise ValueError(f"mesh {field} must contain three values")
        for axis, value in enumerate(values):
            number(value, f"mesh {field}[{axis}]", positive=(field != "origin"))
    if mesh.get("array_order") != "density[z][y][x]":
        raise ValueError("mesh array_order is unsupported")
    for axis in range(3):
        expected = dimensions[axis] * mesh["spacing"][axis]
        if not math.isclose(mesh["physical_dimensions"][axis], expected,
                            rel_tol=1e-10, abs_tol=1e-12):
            raise ValueError("physical dimensions do not match mesh spacing")

    geometry = record["geometry"]
    if not isinstance(geometry, dict):
        raise ValueError("voxel realization geometry must be an object")
    for field in ("retained_voxel_count", "boundary_triangle_count"):
        value = geometry.get(field)
        if type(value) is not int or value <= 0:
            raise ValueError(f"geometry.{field} must be a positive integer")
    threshold_retained = geometry.get("threshold_retained_voxel_count",
                                     geometry["retained_voxel_count"])
    added = geometry.get("attachment_added_voxel_count", 0)
    if (type(threshold_retained) is not int or threshold_retained < 0 or
            type(added) is not int or added < 0 or
            threshold_retained + added != geometry["retained_voxel_count"]):
        raise ValueError("geometry attachment voxel counts are inconsistent")
    number(geometry.get("surface_area"), "geometry.surface_area", positive=True)
    volume = number(geometry.get("enclosed_volume"), "geometry.enclosed_volume",
                    positive=True)
    expected_volume = (geometry["retained_voxel_count"] *
                       mesh["spacing"][0] * mesh["spacing"][1] *
                       mesh["spacing"][2])
    if not math.isclose(volume, expected_volume, rel_tol=1e-10, abs_tol=1e-12):
        raise ValueError("enclosed volume does not match retained voxel volume")

    validation = record["validation"]
    if not isinstance(validation, dict) or not validation:
        raise ValueError("voxel realization validation must be a non-empty object")
    for field in ("watertight", "consistently_oriented", "vertex_manifold",
                  "positive_volume", "thresholded_cells_equal_surface_volume"):
        if validation.get(field) is not True:
            raise ValueError(f"validation.{field} must be true")
    relative_error = number(validation.get("volume_relative_error"),
                            "validation.volume_relative_error")
    actual_relative_error = abs(volume - expected_volume) / expected_volume
    if (relative_error < 0.0 or not math.isclose(
            relative_error, actual_relative_error, rel_tol=1e-10, abs_tol=1e-12)):
        raise ValueError("recorded volume error does not match geometry")
    attachments = record.get("attachments", [])
    if not isinstance(attachments, list):
        raise ValueError("attachments must be a list")
    names = set()
    for item in attachments:
        if (not isinstance(item, dict) or
                set(item) != {"name", "kind", "face", "cells", "added_cells"}):
            raise ValueError("attachment record has an invalid shape")
        _nonempty_text(item["name"], "attachment name")
        if item["name"] in names or item["kind"] not in {
                "support", "load", "sink"}:
            raise ValueError("attachment names and kinds must be valid and unique")
        names.add(item["name"])
        if not isinstance(item["face"], str) or item["face"] not in {
                "x_min", "x_max", "y_min", "y_max", "z_min", "z_max"}:
            raise ValueError("attachment face is invalid")
        if (type(item["added_cells"]) is not int or item["added_cells"] < 0 or
                not isinstance(item["cells"], list) or not item["cells"] or
                item["added_cells"] > len(item["cells"])):
            raise ValueError("attachment cell metrics are invalid")
        for cell in item["cells"]:
            if (not isinstance(cell, list) or len(cell) != 3 or
                    any(type(index) is not int or index < 0 for index in cell) or
                    cell[0] >= dimensions[0] or cell[1] >= dimensions[1] or
                    cell[2] >= dimensions[2]):
                raise ValueError("attachment cell coordinate is outside the mesh")
    mask_artifact = record.get("mask_artifact")
    if mask_artifact is not None:
        if (not isinstance(mask_artifact, dict) or
                set(mask_artifact) != {"file", "format", "array_order", "byte_count", "sha256"} or
                not isinstance(mask_artifact["file"], str) or
                not mask_artifact["file"] or
                mask_artifact["format"] != "uint8_binary" or
                mask_artifact["array_order"] != "mask[z][y][x]" or
                type(mask_artifact["byte_count"]) is not int or
                mask_artifact["byte_count"] != math.prod(dimensions) or
                not isinstance(mask_artifact["sha256"], str) or
                len(mask_artifact["sha256"]) != 64):
            raise ValueError("mask artifact metadata is invalid")
    return record


def realize_vtu_to_voxel_solid(
    density_vtu,
    *,
    stl_path,
    record_path,
    source_run_id,
    units,
    threshold=0.5,
    attachments=(),
    mask_path=None,
):
    """Threshold a structured 3D density VTU and write a closed STL + record.

    Optional named boundary attachments are unioned into the voxel mask and
    retained in the record. This exports geometry only; it does not perform a
    solid finite-element reanalysis.
    """
    input_path = (None if isinstance(density_vtu, DensityGrid3D)
                  else Path(density_vtu).resolve())
    stl_destination = Path(stl_path).resolve()
    record_destination = Path(record_path).resolve()
    mask_destination = None if mask_path is None else Path(mask_path).resolve()
    output_destinations = [stl_destination, record_destination]
    if mask_destination is not None:
        output_destinations.append(mask_destination)
    if (len(set(output_destinations)) != len(output_destinations) or
            input_path in output_destinations):
        raise ValueError("density input and realization outputs must be distinct")
    run_id = _nonempty_text(source_run_id, "source_run_id")
    declared_units = _nonempty_text(units, "units")

    grid = density_vtu if input_path is None else read_vtu_density_3d(input_path)
    mask = threshold_mask(grid, threshold)
    threshold_retained_voxels = sum(
        value for plane in mask for row in plane for value in row
    )
    if threshold_retained_voxels == 0 and not attachments:
        raise ValueError("realization threshold retained no voxels")
    attachment_result = None
    if attachments:
        attachment_result = add_voxel_boundary_attachments(grid, mask, attachments)
        mask = attachment_result.mask
    retained_voxels = sum(value for plane in mask for row in plane for value in row)
    if retained_voxels == 0:
        raise ValueError("realization and attachments retained no voxels")
    if attachments and _face_connected_component_count(mask) != 1:
        raise ValueError(
            "boundary-attached 3D realization must form one face-connected solid"
        )
    mask_grid = DensityGrid3D(
        grid.nx, grid.ny, grid.nz, grid.origin, grid.spacing, grid.dimensions,
        tuple(tuple(tuple(float(value) for value in row) for row in plane)
              for plane in mask),
    )
    surface = extract_voxel_surface(mask_grid, threshold=0.5)
    enclosed_volume = validate_closed_surface(surface)
    mask_data = bytes(value for plane in mask for row in plane for value in row)
    mask_artifact = None
    if mask_destination is not None:
        mask_artifact = {
            "file": os.path.relpath(mask_destination, record_destination.parent),
            "format": "uint8_binary",
            "array_order": "mask[z][y][x]",
            "byte_count": len(mask_data),
            "sha256": hashlib.sha256(mask_data).hexdigest(),
        }
    record = _build_record(
        grid=grid,
        threshold=float(threshold),
        source_run_id=run_id,
        units=declared_units,
        surface=surface,
        retained_voxels=retained_voxels,
        threshold_retained_voxels=threshold_retained_voxels,
        attachment_result=attachment_result,
        enclosed_volume=enclosed_volume,
        mask_artifact=mask_artifact,
    )
    if not math.isfinite(record["geometry"]["surface_area"]):
        raise ValueError("realized surface area must be finite")
    record_text = json.dumps(record, indent=2, sort_keys=True, allow_nan=False) + "\n"

    # Validate and serialize before creating output directories or files.
    for destination in output_destinations:
        destination.parent.mkdir(parents=True, exist_ok=True)
    temp_paths = []
    try:
        for destination, writer in (
            (stl_destination, lambda path: write_ascii_stl(surface, path)),
            (record_destination, lambda path: Path(path).write_text(
                record_text, encoding="utf-8")),
        ):
            descriptor, name = tempfile.mkstemp(
                prefix=f".{destination.name}.", suffix=".tmp",
                dir=destination.parent,
            )
            os.close(descriptor)
            temporary = Path(name)
            temp_paths.append(temporary)
            writer(temporary)
        if mask_destination is not None:
            descriptor, name = tempfile.mkstemp(
                prefix=f".{mask_destination.name}.", suffix=".tmp",
                dir=mask_destination.parent,
            )
            temporary = Path(name)
            temp_paths.append(temporary)
            with os.fdopen(descriptor, "wb") as stream:
                stream.write(mask_data)
        for temporary, destination in zip(temp_paths, output_destinations):
            os.replace(temporary, destination)
    finally:
        for temporary in temp_paths:
            temporary.unlink(missing_ok=True)

    return VoxelRealizationResult(
        surface=surface,
        record=record,
        stl_path=stl_destination,
        record_path=record_destination,
        mask_path=mask_destination,
    )


def read_voxel_realization_record(path):
    """Read and minimally validate a versioned 3D voxel realization record."""
    try:
        record = json.loads(Path(path).read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as error:
        raise ValueError(f"cannot read voxel realization record: {error}") from error
    if (not isinstance(record, dict) or
            record.get("schema_version") != VOXEL_REALIZATION_SCHEMA_VERSION or
            record.get("format") != VOXEL_REALIZATION_FORMAT):
        raise ValueError("unsupported voxel realization record format")
    required = {"source_run_id", "units", "threshold", "mesh", "geometry", "validation"}
    if not required.issubset(record):
        raise ValueError("voxel realization record is missing required fields")
    _nonempty_text(record["source_run_id"], "source_run_id")
    _nonempty_text(record["units"], "units")
    threshold = record["threshold"]
    if (isinstance(threshold, bool) or not isinstance(threshold, (int, float)) or
            not math.isfinite(threshold) or not 0.0 <= threshold <= 1.0):
        raise ValueError("record threshold must be finite and in [0, 1]")
    if not isinstance(record["mesh"], dict) or not isinstance(record["geometry"], dict):
        raise ValueError("voxel realization mesh and geometry must be objects")
    if not isinstance(record["validation"], dict) or not record["validation"]:
        raise ValueError("voxel realization validation must be a non-empty object")
    _validate_voxel_record(record)
    mask_artifact = record.get("mask_artifact")
    if mask_artifact is not None:
        mask_path = Path(path).resolve().parent / mask_artifact["file"]
        try:
            mask_data = mask_path.read_bytes()
        except OSError as error:
            raise ValueError(f"cannot read voxel mask artifact: {error}") from error
        if (len(mask_data) != mask_artifact["byte_count"] or
                hashlib.sha256(mask_data).hexdigest() != mask_artifact["sha256"]):
            raise ValueError("voxel mask artifact does not match its recorded metadata")
        if any(value not in (0, 1) for value in mask_data):
            raise ValueError("voxel mask artifact must contain only binary values")
    return record
