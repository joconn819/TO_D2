"""Versioned, validated JSON records for realized topology designs."""

import json
import math
from pathlib import Path
from typing import Mapping, Sequence


SCHEMA_VERSION = 1


def _finite_number(value, name, *, positive=False, minimum=None, maximum=None):
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ValueError(f"{name} must be a finite number")
    numeric = float(value)
    if not math.isfinite(numeric):
        raise ValueError(f"{name} must be finite")
    if positive and numeric <= 0.0:
        raise ValueError(f"{name} must be positive")
    if minimum is not None and numeric < minimum:
        raise ValueError(f"{name} must be at least {minimum}")
    if maximum is not None and numeric > maximum:
        raise ValueError(f"{name} must be at most {maximum}")
    return numeric


def _nonempty_text(value, name):
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"{name} must be a non-empty string")
    return value.strip()


def _tag_list(values, name):
    if (not isinstance(values, Sequence) or isinstance(values, (str, bytes))
            or not values):
        raise ValueError(f"{name} must contain at least one boundary tag")
    tags = [_nonempty_text(value, name) for value in values]
    if len(set(tags)) != len(tags):
        raise ValueError(f"{name} must not contain duplicate tags")
    return tags


def _json_safe(value, name="validation_metrics"):
    if value is None or isinstance(value, (str, bool, int)):
        return
    if isinstance(value, float):
        if not math.isfinite(value):
            raise ValueError(f"{name} values must be finite JSON numbers")
        return
    if isinstance(value, (list, tuple)):
        for index, item in enumerate(value):
            _json_safe(item, f"{name}[{index}]")
        return
    if isinstance(value, dict):
        for key, item in value.items():
            if not isinstance(key, str):
                raise ValueError(f"{name} object keys must be strings")
            _json_safe(item, f"{name}.{key}")
        return
    raise ValueError(f"{name} contains a value that is not JSON-safe")


def _validate_record(record):
    if not isinstance(record, dict) or record.get("schema_version") != SCHEMA_VERSION:
        raise ValueError(f"schema_version must be {SCHEMA_VERSION}")
    required = {
        "schema_version", "source_run_id", "units", "threshold", "mesh",
        "boundary_tags", "geometry", "validation",
    }
    if not required.issubset(record):
        raise ValueError("realization record is missing required fields")
    _nonempty_text(record["source_run_id"], "source_run_id")
    _nonempty_text(record["units"], "units")
    _finite_number(record["threshold"], "threshold", minimum=0.0, maximum=1.0)

    mesh = record["mesh"]
    if not isinstance(mesh, dict) or not {"dimensions", "spacing"}.issubset(mesh):
        raise ValueError("mesh must include dimensions and spacing")
    dimensions, spacing = mesh["dimensions"], mesh["spacing"]
    if (not isinstance(dimensions, list) or len(dimensions) not in (2, 3) or
            any(type(value) is not int or value <= 0 for value in dimensions)):
        raise ValueError("mesh dimensions must be two or three positive integers")
    if (not isinstance(spacing, list) or len(spacing) != len(dimensions)):
        raise ValueError("mesh spacing must match the mesh dimension")
    for axis, value in enumerate(spacing):
        _finite_number(value, f"mesh spacing[{axis}]", positive=True)

    tags = record["boundary_tags"]
    if not isinstance(tags, dict) or not {"supports", "loads"}.issubset(tags):
        raise ValueError("boundary_tags must include supports and loads")
    _tag_list(tags["supports"], "support_tags")
    _tag_list(tags["loads"], "load_tags")

    geometry = record["geometry"]
    geometry_fields = {"extrusion_thickness", "area", "enclosed_volume"}
    if not isinstance(geometry, dict) or not geometry_fields.issubset(geometry):
        raise ValueError("geometry must include thickness, area, and volume")
    for key in geometry_fields:
        _finite_number(geometry[key], f"geometry.{key}", positive=True)

    validation = record["validation"]
    if not isinstance(validation, dict) or not validation:
        raise ValueError("validation must be a non-empty object")
    _json_safe(validation)
    return record


def build_realization_record(
    *,
    source_run_id: str,
    units: str,
    threshold: float,
    mesh_dimensions: Sequence[int],
    mesh_spacing: Sequence[float],
    support_tags: Sequence[str],
    load_tags: Sequence[str],
    extrusion_thickness: float,
    realized_area: float,
    enclosed_volume: float,
    validation_metrics: Mapping,
) -> dict:
    """Build and validate a version-1 realization record.

    Dimensions and spacing contain two entries for the current planar MVP and
    may contain three for later native-3D realizations. ``realized_area`` and
    ``enclosed_volume`` use the declared length unit (area and volume powers
    are implicit in the metric names).
    """
    if (not isinstance(mesh_dimensions, Sequence) or
            isinstance(mesh_dimensions, (str, bytes))):
        raise ValueError("mesh_dimensions must be a sequence")
    if (not isinstance(mesh_spacing, Sequence) or
            isinstance(mesh_spacing, (str, bytes))):
        raise ValueError("mesh_spacing must be a sequence")
    if not isinstance(validation_metrics, Mapping) or not validation_metrics:
        raise ValueError("validation_metrics must be a non-empty mapping")

    record = {
        "schema_version": SCHEMA_VERSION,
        "source_run_id": _nonempty_text(source_run_id, "source_run_id"),
        "units": _nonempty_text(units, "units"),
        "threshold": _finite_number(threshold, "threshold", minimum=0.0, maximum=1.0),
        "mesh": {
            "dimensions": list(mesh_dimensions),
            "spacing": [float(value) for value in mesh_spacing],
        },
        "boundary_tags": {
            "supports": _tag_list(support_tags, "support_tags"),
            "loads": _tag_list(load_tags, "load_tags"),
        },
        "geometry": {
            "extrusion_thickness": _finite_number(
                extrusion_thickness, "extrusion_thickness", positive=True
            ),
            "area": _finite_number(realized_area, "realized_area", positive=True),
            "enclosed_volume": _finite_number(
                enclosed_volume, "enclosed_volume", positive=True
            ),
        },
        "validation": dict(validation_metrics),
    }
    return _validate_record(record)


def write_realization_record(path, record):
    """Write a validated record as deterministic, human-readable JSON."""
    validated = _validate_record(record)
    destination = Path(path)
    destination.parent.mkdir(parents=True, exist_ok=True)
    encoded = json.dumps(validated, indent=2, sort_keys=True, allow_nan=False) + "\n"
    destination.write_text(encoded, encoding="utf-8")
    return destination


def read_realization_record(path):
    """Read and validate a versioned realization record."""
    try:
        record = json.loads(Path(path).read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as error:
        raise ValueError(f"cannot read realization record: {error}") from error
    return _validate_record(record)
