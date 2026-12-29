"""Load and validate a small, versioned TO_D2 run configuration."""

import csv
import hashlib
import json
import math
import os
import re
from copy import deepcopy
from pathlib import Path

from gmsh_mesh import (GmshMeshError, inspect_gmsh, inspect_structured_active_quad_grid,
                       inspect_structured_quad_grid)


class CaseConfigError(ValueError):
    """Raised when a case file cannot be used by the application."""


DEFAULTS = {
    "schema_version": 1,
    "run_mode": "optimization",
    "physics": "elasticity",
    "benchmark": "cantilever",
    "formulation": "NAND",
    "dimension": 2,
    "domain_regions": [],
    "material_table": {},
    "optimizer": "OC",
    "linear_solver": "SparseDirectUMFPACK",
    "operator_representation": "assembled",
    "preconditioner": "automatic",
    "discretization": {
        "polynomial_degree": 1,
        "kinematics": "plane_strain",
    },
    "solver_options": {
        "relative_tolerance": 1e-10,
        "maximum_iterations": 1000,
    },
    "operator": "symmetric",
    "backend": "serial",
    "mesh": {
        "type": "generated_rectangle",
        "file": "",
        "samples_file": "",
        "bounds": [],
        "clamp_group": "",
        "load_group": "",
        "physical_boundary_ids": {},
        "physical_boundary_fluxes": {},
        "nx": 40,
        "ny": 20,
        "nz": 1,
        "refinement_level": 0,
        "effective_subdivisions": [],
        "origin": [0.0, 0.0],
        "width": 2.0,
        "height": 1.0,
        "depth": 1.0,
    },
    "material": {
        "young_modulus": 1.0,
        "poisson_ratio": 0.3,
        "thermal_conductivity": 1.0,
    },
    "load": {
        "aggregation": "weighted_sum",
        "objective_case": None,
        "vertical_traction": -1.0,
        "vertical_resultant": None,
        "point_force": -1.0,
        "cases": [],
        "heat_source": 1.0,
        "design_dependent_source": False,
        "source_regions": [],
        "sampled_source": None,
        "sampled_body_force": None,
        "boundary_fluxes": {},
        "patch": {
            "center_y": 0.5,
            "center_z": 0.5,
            "width_y": 0.2,
            "width_z": 0.2,
        },
        "sink": {
            "center_y": 0.5,
            "width_y": 1.0,
        },
        "sinks": [],
        "sink_patch_3d": {
            "face": "x_min",
            "ranges": {"y": [0.0, 1.0], "z": [0.0, 1.0]},
        },
    },
    "optimization": {
        "volume_fraction": 0.4,
        "iterations": 50,
        "filter_radius": 0.15,
        "filter_storage": "csr",
        "design_filter": "two_field_density",
        "projection_threshold": 0.5,
        "projection_mode": "single",
        "projection_threshold_offset": 0.05,
        "projection_beta": 1.0,
        "projection_beta_final": None,
        "projection_beta_continuation_iterations": 0,
        "regularization_type": "none",
        "regularization_weight": 0.0,
        "regularization_weight_final": None,
        "regularization_continuation_iterations": 0,
        "regularization_length_scale": 1.0,
        "move_limit": 0.2,
        "penalty": 3.0,
        "penalty_final": None,
        "penalty_continuation_iterations": 0,
        "material_interpolation": "SIMP",
        "ramp_parameter": 3.0,
        "ramp_parameter_final": None,
        "ramp_parameter_continuation_iterations": 0,
        "minimum_density": 1e-3,
        "minimum_stiffness_ratio": 1e-3,
        "minimum_conductivity_ratio": 1e-3,
        "initial_design_file": None,
        "change_tolerance": 0.0,
        "oc_line_search": False,
        "spectral_gradient": False,
        "spectral_density_metric": False,
        "spectral_quasi_newton": False,
        "mma_line_search": False,
        "mma_scaled_regularization": False,
        "stationarity_tolerance": None,
        "stationarity_metric": None,
        "beso_rate_decay_iterations": 0,
        "beso_final_evolutionary_rate": 0.005,
        "beso_stability_window": 0,
        "beso_volume_evolution_rate": 0.0,
        "beso_maximum_addition_ratio": 0.02,
        "beso_swap_budget_ratio": 0.0,
        "beso_swap_tabu_updates": 0,
        "beso_maximum_member_width_cells": 0,
        "beso_maximum_member_width_penalty": 0.0,
        "beso_local_volume_radius_cells": 0,
        "beso_local_volume_max_fraction": 0.5,
        "beso_local_volume_dual_step": 1.0,
        "beso_local_volume_multiplier_cap": 100.0,
        "beso_local_volume_ks_tolerance": 0.02,
        "beso_candidate_reanalysis_count": 0,
        "beso_candidate_reanalysis_state_count": 1,
        "beso_candidate_reanalysis_state_interval": 10,
        "beso_candidate_reanalysis_cg_iterations": 40,
        "beso_initialization": "full",
        "beso_initial_seed": 0,
    },
    "implicit_heat_reference": {
        "density": 0.65,
        "minimum_density": 0.05,
        "minimum_conductivity_ratio": 0.02,
        "simp_exponent": 3.0,
        "source": 4.0,
        "source_samples_file": "",
        "nitsche_penalty": 10.0,
        "ghost_penalty": 0.5,
        "preconditioner": "ssor",
        "ssor_omega": 1.4,
        "chebyshev_degree": 3,
        "dirichlet_box_boundary_tags": [],
        "dirichlet_box_boundary_values": {},
        "dirichlet_box_boundary_samples_files": {},
    },
    "implicit_heat_nested_optimization": {
        "stable_updates": 5,
        "maximum_active_cells": 512,
        "initial_design_file": None,
    },
    "implicit_elasticity_reference": {
        "young_modulus": 1.0,
        "poisson_ratio": 0.3,
        "nitsche_penalty": 40.0,
        "ghost_penalty": 0.0,
        "ssor_omega": 1.2,
        "chebyshev_degree": 4,
        "reference_point": [0.08, -0.06],
        "displacement_offset": [0.04, -0.02],
        "displacement_gradient": [[0.03, 0.02], [-0.01, -0.025]],
        "dirichlet_box_boundary_tags": [],
    },
    "response": {
        "type": "compliance",
        "projection": None,
        "magnitude": None,
        "region": {
            "name": "",
            "x_min": 0.0,
            "x_max": 1.0,
            "y_min": 0.0,
            "y_max": 1.0,
            "z_min": 0.0,
            "z_max": 1.0,
        },
    },
    "constraints": [],
    "realization": {
        "enabled": False,
        "threshold": 0.5,
        "extrusion_thickness": 0.05,
        "solid_polynomial_degree": 1,
        "solid_refinement_level": 0,
        "units": "m",
        "attachments": [],
    },
    "outputs": {
        "directory": "results",
        "density_field": "final",
        "projection_field": None,
        "report_maximum_von_mises_stress": False,
    },
}

_OPTIMIZER_CAPABILITY_FILE = (
    Path(__file__).resolve().parents[1]
    / "Optimizers" / "optimizer_capabilities.json"
)
_OPTIMIZER_CAPABILITY_DATA = json.loads(
    _OPTIMIZER_CAPABILITY_FILE.read_text(encoding="utf-8")
)
if _OPTIMIZER_CAPABILITY_DATA.get("schema_version") != 1:
    raise RuntimeError("unsupported optimizer capability schema version")
OPTIMIZER_CAPABILITIES = {
    item["name"]: {
        "enum": item["enum"],
        "formulations": set(item["formulations"]),
        "supported_physics": set(item.get("supported_physics", [])),
        "dimensions": set(item.get("dimensions", [])),
        "benchmarks": set(item.get("benchmarks", [])),
        "design_variables": set(item["design_variables"]),
        "requires_objective_gradient": item["requires_objective_gradient"],
        "supports_binary_design": "binary_design" in item["design_variables"],
        "maximum_inequality_constraints": item[
            "maximum_inequality_constraints"
        ],
        "maximum_design_cells": item.get("maximum_design_cells"),
        "maximum_design_cells_by_physics": item.get(
            "maximum_design_cells_by_physics", {}
        ),
        "maximum_state_dofs_by_physics": item.get(
            "maximum_state_dofs_by_physics", {}
        ),
        "maximum_optimizer_system_dimension_by_physics": item.get(
            "maximum_optimizer_system_dimension_by_physics", {}
        ),
        "constraint_kinds": set(item["constraint_kinds"]),
        "equality_constraints": item["equality_constraints"],
        "requires_hessian": item["requires_hessian"],
        "requires_constraint_gradients": item["requires_constraint_gradients"],
        "design_bounds": item["design_bounds"],
        "subproblem_solver": item["subproblem_solver"],
    }
    for item in _OPTIMIZER_CAPABILITY_DATA["optimizers"]
}


def optimizer_capabilities(name):
    """Return declared support for an implemented optimizer or raise clearly."""
    try:
        return OPTIMIZER_CAPABILITIES[name]
    except KeyError as error:
        raise CaseConfigError(
            f"optimizer {name!r} is not implemented; available methods: "
            + ", ".join(sorted(OPTIMIZER_CAPABILITIES))
        ) from error


def structured_design_domain_identity(case, case_path=None):
    """Return the fingerprint, design-cell count, and ordering for a structured field."""
    dimension = case["dimension"]
    mesh = case["mesh"]
    subdivisions = mesh["effective_subdivisions"][:dimension]
    cell_count = math.prod(subdivisions)
    roles = [0] * cell_count
    if mesh["type"] == "gmsh":
        if "domain_role_codes_yx" in mesh:
            roles = list(mesh["domain_role_codes_yx"])
        elif case["benchmark"] == "l_bracket" and dimension == 2:
            roles = [2] * cell_count
            for x, y in mesh["active_cells_xy"]:
                roles[y * subdivisions[0] + x] = 0
        else:
            raise CaseConfigError("cannot derive Gmsh design roles")
    elif case["domain_regions"]:
        axes = ("x", "y", "z")[:dimension]
        origins = mesh["origin"]
        extents = [mesh[key] for key in ("width", "height", "depth")[:dimension]]
        spacings = [extent / count for extent, count in zip(extents, subdivisions)]
        for region in case["domain_regions"]:
            indices = []
            for axis, origin, spacing in zip(axes, origins, spacings):
                interval = region["bounds"][axis]
                indices.append((round((interval[0] - origin) / spacing),
                                round((interval[1] - origin) / spacing)))
            code = {"design": 0, "nondesign_solid": 1,
                    "nondesign_void": 2}[region["role"]]
            nx = subdivisions[0]
            ny = subdivisions[1]
            if dimension == 2:
                for y in range(*indices[1]):
                    for x in range(*indices[0]):
                        roles[y * nx + x] = code
            else:
                nz = subdivisions[2]
                for z in range(*indices[2]):
                    for y in range(*indices[1]):
                        for x in range(*indices[0]):
                            roles[(z * ny + y) * nx + x] = code
    if len(roles) != cell_count or any(code not in (0, 1, 2) for code in roles):
        raise CaseConfigError("cannot derive the structured design-cell ordering")
    identity = {
        "dimension": dimension,
        "mesh_type": mesh["type"],
        "effective_subdivisions": subdivisions,
        "origin": mesh["origin"],
        "extents": [mesh[key] for key in ("width", "height", "depth")[:dimension]],
        "role_codes_structured_order": roles,
    }
    if mesh["type"] == "gmsh":
        if case_path is None:
            raise CaseConfigError("Gmsh heat restart identity needs the case path")
        mesh_path = (Path(case_path).resolve().parent / mesh["file"]).resolve()
        try:
            identity["mesh_sha256"] = hashlib.sha256(mesh_path.read_bytes()).hexdigest()
        except OSError as error:
            raise CaseConfigError(f"cannot fingerprint Gmsh restart mesh: {error}") from error
        identity["boundary_remapping"] = (mesh["gmsh_boundary_remapping"]
            if "gmsh_boundary_remapping" in mesh else
            {"clamp": mesh["gmsh_clamp_boundary_id"], "load": mesh["gmsh_load_boundary_id"]})
    canonical = json.dumps(identity, sort_keys=True, separators=(",", ":"))
    order = ("active_design_cells_ascending_structured_index_yx" if dimension == 2
             else "active_design_cells_ascending_structured_index_zyx")
    return hashlib.sha256(canonical.encode("utf-8")).hexdigest(), roles.count(0), order


# Kept for callers that use the original heat-specific helper name.
heat_design_domain_identity = structured_design_domain_identity

def load_body_force_grid(reference, case_path, mesh):
    """Read an aligned Cartesian force-density grid in physical coordinates."""
    if not isinstance(reference, str) or not reference or Path(reference).is_absolute():
        raise CaseConfigError("load.sampled_body_force must be a relative JSON path")
    path = (Path(case_path).resolve().parent / reference).resolve()
    try:
        if path.stat().st_size > 256 * 1024:
            raise CaseConfigError("sampled body force must be at most 256 KiB")
        grid = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, UnicodeError, json.JSONDecodeError) as error:
        raise CaseConfigError(f"cannot read sampled body force: {error}") from error
    dimension = len(mesh["origin"])
    axes = ("x", "y", "z")[:dimension]
    fields = {"frame", "units", "interpolation", "lower", "upper", "values"} | {
        "n" + axis for axis in axes}
    if not isinstance(grid, dict) or set(grid) != fields:
        raise CaseConfigError("sampled body force has invalid fields")
    interpolation = "bilinear" if dimension == 2 else "trilinear"
    if (grid["frame"] != "global_cartesian" or grid["interpolation"] != interpolation or
            not isinstance(grid["units"], str) or not grid["units"].strip()):
        raise CaseConfigError(f"sampled body force requires global_cartesian, {interpolation} and a force-density unit label")
    sizes = [grid["n" + axis] for axis in axes]
    cells = mesh["effective_subdivisions"]
    if (any(type(n) is not int or n < 2 for n in sizes) or
            math.prod(sizes) > 4096 or any(s % (n-1) for s, n in zip(cells, sizes))):
        raise CaseConfigError("sampled body-force grid must have at most 4096 nodes aligned with mesh faces")
    origin = mesh["origin"]
    extents = [mesh["width"], mesh["height"]] + ([mesh["depth"]] if dimension == 3 else [])
    expected = (origin, [a+b for a, b in zip(origin, extents)])
    for key, bounds in zip(("lower", "upper"), expected):
        value = grid[key]
        if (not isinstance(value, list) or len(value) != dimension or
                any(not _finite_number(v) for v in value) or
                any(not math.isclose(v, b, rel_tol=0., abs_tol=1e-12)
                    for v, b in zip(value, bounds))):
            raise CaseConfigError("sampled body-force bounds must match the physical mesh")
    values = grid["values"]
    if (not isinstance(values, list) or len(values) != math.prod(sizes) or
            any(not isinstance(v, list) or len(v) != dimension or
                any(not _finite_number(c) for c in v) for v in values)):
        raise CaseConfigError("sampled body-force values must be finite Cartesian vectors with x varying fastest")
    return grid


def _validate_sampled_source(sampled_source, case_path, label, dimension,
                             physics, mesh_type, source_regions):
    if sampled_source is None:
        return
    expected_mesh = "generated_rectangle" if dimension == 2 else "generated_box"
    if (physics != "heat" or dimension not in (2, 3) or
            mesh_type != expected_mesh):
        raise CaseConfigError(
            f"{label} currently requires 2D heat on a generated_rectangle "
            "or 3D heat on a generated_box"
        )
    if not isinstance(sampled_source, str) or not sampled_source.strip():
        raise CaseConfigError(f"{label} must be a non-empty CSV path")
    if Path(sampled_source).is_absolute():
        raise CaseConfigError(f"{label} must be relative to the case file")
    sampled_path = (case_path.parent / sampled_source).resolve()
    try:
        if sampled_path.stat().st_size > 256 * 1024:
            raise CaseConfigError(f"{label} CSV must be at most 256 KiB")
        source_text = sampled_path.read_text(encoding="utf-8")
        if '"' in source_text:
            raise CaseConfigError(f"{label} CSV must not use quoted fields")
        rows = list(csv.reader(source_text.splitlines()))
    except CaseConfigError:
        raise
    except (OSError, csv.Error, UnicodeError) as error:
        raise CaseConfigError(f"cannot read {label} CSV: {error}") from error
    layers = []
    current_layer = []
    separator_at_end = False
    for row in rows:
        if not row or all(not field.strip() for field in row):
            if dimension != 3:
                raise CaseConfigError(f"{label} 2D CSV must not contain blank rows")
            if not current_layer:
                raise CaseConfigError(f"{label} CSV contains an empty z layer")
            layers.append(current_layer)
            current_layer = []
            separator_at_end = True
        else:
            current_layer.append(row)
            separator_at_end = False
    if separator_at_end:
        raise CaseConfigError(f"{label} CSV must not end with a blank z separator")
    if current_layer:
        layers.append(current_layer)
    if dimension == 2 and len(layers) != 1:
        raise CaseConfigError(f"{label} 2D CSV must be one grid")
    if dimension == 3 and len(layers) < 2:
        raise CaseConfigError(f"{label} 3D CSV must contain at least two z layers")
    if not layers or any(len(layer) < 2 for layer in layers):
        raise CaseConfigError(f"{label} must contain at least two rows per layer")
    row_lengths = {len(row) for layer in layers for row in layer}
    if len(row_lengths) != 1:
        raise CaseConfigError(f"{label} CSV rows must have equal lengths")
    columns = next(iter(row_lengths))
    if columns < 2:
        raise CaseConfigError(f"{label} must contain at least 2 rows and 2 columns")
    if len({len(layer) for layer in layers}) != 1:
        raise CaseConfigError(f"{label} z layers must have equal row counts")
    if sum(len(layer) * columns for layer in layers) > 4096:
        raise CaseConfigError(f"{label} may contain at most 4096 samples")
    try:
        if any(not math.isfinite(float(value)) or float(value) < 0.0
               for layer in layers for row in layer for value in row):
            raise ValueError
    except ValueError as error:
        raise CaseConfigError(
            f"{label} values must be finite and nonnegative"
        ) from error
    if any(region.get("name") == "__sampled_grid"
           for region in source_regions if isinstance(region, dict)):
        region_label = label.rsplit(".", 1)[0] + ".source_regions"
        raise CaseConfigError(
            f"{region_label} may not use the reserved name __sampled_grid"
        )


def _validate_implicit_elasticity_reference(case, resolved, case_path):
    """Validate the bounded sampled cut-elasticity patch reference."""
    if (resolved["physics"] != "elasticity" or resolved["dimension"] != 2 or
            resolved["benchmark"] != "implicit_elasticity_reference" or
            resolved["run_mode"] != "fixed_density_reference" or
            resolved["formulation"] != "NAND" or
            resolved["mesh"]["type"] != "sampled_level_set"):
        raise CaseConfigError(
            "sampled_level_set elasticity requires a 2D implicit_elasticity_reference "
            "in fixed_density_reference mode with formulation=NAND")
    if (case.get("constraints", []) or case.get("domain_regions", []) or
            resolved["realization"]["enabled"]):
        raise CaseConfigError("sampled elasticity reference does not support constraints, domain_regions, or realization")
    if resolved["backend"] != "serial" or resolved["outputs"]["density_field"] != "none":
        raise CaseConfigError("sampled elasticity reference requires backend=serial and outputs.density_field=none")
    if resolved["optimization"]["iterations"] != 0:
        raise CaseConfigError("optimization.iterations must be zero in fixed_density_reference mode")
    mesh = resolved["mesh"]
    nx, ny = mesh["nx"], mesh["ny"]
    sample_limit = 10000 if resolved["linear_solver"] == "SparseDirectUMFPACK" else 40000
    if type(nx) is not int or type(ny) is not int or nx < 2 or ny < 2 or nx * ny > sample_limit:
        raise CaseConfigError(f"sampled elasticity mesh requires nodal counts >=2 and at most {sample_limit} samples for this linear solver")
    bounds = mesh["bounds"]
    if (not isinstance(bounds, list) or len(bounds) != 4 or
            any(not _finite_number(v) for v in bounds) or
            not bounds[0] < bounds[1] or not bounds[2] < bounds[3]):
        raise CaseConfigError("sampled_level_set mesh.bounds must be [x_min,x_max,y_min,y_max] with increasing finite bounds")
    sample_file = mesh["samples_file"]
    if not isinstance(sample_file, str) or not sample_file.strip() or Path(sample_file).is_absolute():
        raise CaseConfigError("sampled_level_set mesh.samples_file must be a case-relative CSV path")
    try:
        sample_path = (case_path.parent / sample_file).resolve()
        if sample_path.stat().st_size > 1024 * 1024:
            raise CaseConfigError("sampled_level_set mesh.samples_file must be at most 1 MiB")
        content = sample_path.read_text(encoding="utf-8")
        if '"' in content:
            raise CaseConfigError("sampled_level_set mesh.samples_file must not use quoted CSV fields")
        values = [[float(x) for x in row] for row in csv.reader(content.splitlines())]
    except CaseConfigError:
        raise
    except (OSError, csv.Error, UnicodeError, ValueError) as error:
        raise CaseConfigError(f"cannot read sampled_level_set mesh.samples_file: {error}") from error
    if len(values) != ny or any(len(row) != nx for row in values) or any(not math.isfinite(v) for row in values for v in row):
        raise CaseConfigError("sampled_level_set CSV must have mesh.ny rows, mesh.nx columns, and finite values")
    if not any(v < 0 for row in values for v in row):
        raise CaseConfigError("sampled elasticity level set must contain negative interior samples")
    reference = resolved["implicit_elasticity_reference"]
    for key in ("young_modulus", "poisson_ratio", "nitsche_penalty"):
        if not _finite_number(reference[key]):
            raise CaseConfigError(f"implicit_elasticity_reference.{key} must be finite")
    if reference["young_modulus"] <= 0 or not -1 < reference["poisson_ratio"] < 0.5 or reference["nitsche_penalty"] <= 0:
        raise CaseConfigError("sampled elasticity requires E>0, -1<nu<0.5, and positive Nitsche penalty")
    if (not _finite_number(reference["ghost_penalty"]) or reference["ghost_penalty"] < 0 or
            not _finite_number(reference["ssor_omega"]) or not 0 < reference["ssor_omega"] < 2):
        raise CaseConfigError("sampled elasticity ghost_penalty must be nonnegative and ssor_omega must be in (0,2)")
    if (type(reference["chebyshev_degree"]) is not int or
            not 1 <= reference["chebyshev_degree"] <= 12):
        raise CaseConfigError("sampled elasticity chebyshev_degree must be an integer from 1 through 12")
    if resolved["linear_solver"] not in {"SparseDirectUMFPACK", "CG", "CGJacobi", "CGSSOR", "CGChebyshev"}:
        raise CaseConfigError("sampled elasticity linear_solver must be SparseDirectUMFPACK, CG, CGJacobi, CGSSOR, or CGChebyshev")
    for key, length in (("reference_point", 2), ("displacement_offset", 2)):
        if not isinstance(reference[key], list) or len(reference[key]) != length or any(not _finite_number(v) for v in reference[key]):
            raise CaseConfigError(f"implicit_elasticity_reference.{key} must contain two finite values")
    gradient = reference["displacement_gradient"]
    if (not isinstance(gradient, list) or len(gradient) != 2 or
            any(not isinstance(row, list) or len(row) != 2 or any(not _finite_number(v) for v in row) for row in gradient)):
        raise CaseConfigError("implicit_elasticity_reference.displacement_gradient must be a 2x2 finite array")
    tags = reference["dirichlet_box_boundary_tags"]
    if (not isinstance(tags, list) or
            any(type(tag) is not int or tag not in {10, 11, 12, 13} for tag in tags) or
            len(set(tags)) != len(tags)):
        raise CaseConfigError("implicit_elasticity_reference.dirichlet_box_boundary_tags must be unique box tags 10, 11, 12, or 13")
    return resolved


def _validate_implicit_heat_reference(case, resolved, case_path):
    """Validate sampled cut-heat reference or nested-density cases."""
    nested_optimization = (
        resolved["benchmark"] == "implicit_heat_nested_optimization"
    )
    expected_mode = (
        "nested_density_optimization" if nested_optimization
        else "fixed_density_reference"
    )
    if (resolved["physics"] != "heat" or resolved["dimension"] != 2 or
            resolved["benchmark"] not in {
                "implicit_heat_reference", "implicit_heat_nested_optimization"
            } or
            resolved["run_mode"] != expected_mode or
            resolved["formulation"] != "NAND" or
            resolved["mesh"]["type"] != "sampled_level_set"):
        raise CaseConfigError(
            "sampled_level_set heat requires a 2D NAND "
            "implicit_heat_reference/fixed_density_reference or "
            "implicit_heat_nested_optimization/nested_density_optimization case"
        )
    if nested_optimization and resolved["optimizer"] != "MMA":
        raise CaseConfigError(
            "sampled nested cut-heat optimization currently requires optimizer=MMA"
        )
    if nested_optimization:
        nested = resolved["implicit_heat_nested_optimization"]
        if (type(nested["stable_updates"]) is not int or
                not 1 <= nested["stable_updates"] <= 100):
            raise CaseConfigError(
                "implicit_heat_nested_optimization.stable_updates must be an integer from 1 to 100"
            )
        if (type(nested["maximum_active_cells"]) is not int or
                not 1 <= nested["maximum_active_cells"] <= 16384):
            raise CaseConfigError(
                "implicit_heat_nested_optimization.maximum_active_cells must be an integer from 1 to 16384"
            )
    if case.get("constraints", []) or case.get("domain_regions", []):
        raise CaseConfigError(
            "sampled cut-heat cases do not support constraints or domain_regions"
        )
    if resolved["realization"]["enabled"]:
        raise CaseConfigError(
            "sampled cut-heat cases do not support realization"
        )
    if resolved["backend"] != "serial":
        raise CaseConfigError(
            "sampled cut-heat reference currently requires backend=serial"
        )
    if nested_optimization:
        if resolved["outputs"]["density_field"] not in {"final", "none"}:
            raise CaseConfigError(
                "sampled nested cut-heat optimization outputs.density_field must be final or none"
            )
    else:
        if resolved["outputs"]["density_field"] != "none":
            raise CaseConfigError(
                "sampled implicit heat reference does not write a density field; set outputs.density_field=none"
            )
        if resolved["optimization"]["iterations"] != 0:
            raise CaseConfigError(
                "optimization.iterations must be zero in fixed_density_reference mode"
            )
    mesh = resolved["mesh"]
    nx, ny = mesh["nx"], mesh["ny"]
    if type(nx) is not int or nx < 2 or type(ny) is not int or ny < 2:
        raise CaseConfigError(
            "sampled_level_set mesh.nx and mesh.ny must be nodal counts >= 2"
        )
    sampled_heat_node_limit = 100000 if nested_optimization else 40000
    if nx * ny > sampled_heat_node_limit:
        raise CaseConfigError(
            "sampled_level_set mesh may contain at most "
            f"{sampled_heat_node_limit} nodal samples"
        )
    bounds = mesh["bounds"]
    if (not isinstance(bounds, list) or len(bounds) != 4 or
            any(not _finite_number(value) for value in bounds) or
            not bounds[0] < bounds[1] or not bounds[2] < bounds[3]):
        raise CaseConfigError(
            "sampled_level_set mesh.bounds must be [x_min,x_max,y_min,y_max] with increasing finite bounds"
        )
    sample_file = mesh["samples_file"]
    if (not isinstance(sample_file, str) or not sample_file.strip() or
            Path(sample_file).is_absolute()):
        raise CaseConfigError(
            "sampled_level_set mesh.samples_file must be a case-relative CSV path"
        )
    sample_path = (case_path.parent / sample_file).resolve()
    try:
        sample_file_limit = 16 * 1024 * 1024 if nested_optimization else 1024 * 1024
        if sample_path.stat().st_size > sample_file_limit:
            raise CaseConfigError(
                "sampled_level_set mesh.samples_file must be at most "
                f"{sample_file_limit // (1024 * 1024)} MiB"
            )
        content = sample_path.read_text(encoding="utf-8")
        if '"' in content:
            raise CaseConfigError(
                "sampled_level_set mesh.samples_file must not use quoted CSV fields"
            )
        rows = list(csv.reader(content.splitlines()))
        values = [[float(field) for field in row] for row in rows]
    except CaseConfigError:
        raise
    except (OSError, csv.Error, UnicodeError, ValueError) as error:
        raise CaseConfigError(
            f"cannot read sampled_level_set mesh.samples_file: {error}"
        ) from error
    if len(values) != ny or any(len(row) != nx for row in values):
        raise CaseConfigError(
            "sampled_level_set CSV must have mesh.ny rows and mesh.nx columns"
        )
    if any(not math.isfinite(value) for row in values for value in row):
        raise CaseConfigError(
            "sampled_level_set CSV values must all be finite signed level-set values"
        )

    if nested_optimization:
        # Conservatively count every cell that is not provably outside using
        # the four bilinear-interpolant corner values. The compiled app checks
        # the exact active cut-cell map before starting the optimizer.
        potential_active_cells = 0
        for j in range(ny - 1):
            for i in range(nx - 1):
                corners = (values[j][i], values[j][i + 1],
                           values[j + 1][i + 1], values[j + 1][i])
                scale = max(1.0, *(abs(value) for value in corners))
                tolerance = 32.0 * 2.220446049250313e-16 * scale
                if not all(value > tolerance for value in corners):
                    potential_active_cells += 1
        active_cell_cap = resolved[
            "implicit_heat_nested_optimization"]["maximum_active_cells"]
        if potential_active_cells > active_cell_cap:
            raise CaseConfigError(
                "sampled nested cut-heat geometry may exceed "
                "implicit_heat_nested_optimization.maximum_active_cells "
                f"({potential_active_cells} potential cells > {active_cell_cap})"
            )
        initial_design_file = resolved[
            "implicit_heat_nested_optimization"]["initial_design_file"]
        if initial_design_file is not None:
            if (not isinstance(initial_design_file, str) or
                    not initial_design_file.strip() or
                    Path(initial_design_file).is_absolute()):
                raise CaseConfigError(
                    "implicit_heat_nested_optimization.initial_design_file must be a case-relative JSON path"
                )
            initial_path = (case_path.parent / initial_design_file).resolve()
            try:
                if initial_path.stat().st_size > 16 * 1024 * 1024:
                    raise CaseConfigError(
                        "nested initial design JSON must be at most 16 MiB"
                    )
                initial_data = json.loads(
                    initial_path.read_text(encoding="utf-8"))
            except CaseConfigError:
                raise
            except (OSError, json.JSONDecodeError, UnicodeError) as error:
                raise CaseConfigError(
                    f"cannot read nested initial design JSON: {error}") from error
            required_initial_fields = {
                "schema_version", "cell_order", "grid_nodes", "bounds",
                "level_set_sha256", "values",
            }
            if (not isinstance(initial_data, dict) or
                    set(initial_data) != required_initial_fields or
                    type(initial_data["schema_version"]) is not int or
                    initial_data["schema_version"] != 1 or
                    initial_data["cell_order"] !=
                      "background_cells_row_major_yx" or
                    initial_data["grid_nodes"] != [nx, ny] or
                    initial_data["bounds"] != bounds):
                raise CaseConfigError(
                    "nested initial design JSON must match this sampled grid, bounds, and cell ordering"
                )
            level_set_sha256 = hashlib.sha256(
                sample_path.read_bytes()).hexdigest()
            if initial_data["level_set_sha256"] != level_set_sha256:
                raise CaseConfigError(
                    "nested initial design level-set fingerprint does not match this case"
                )
            initial_values = initial_data["values"]
            minimum_density = resolved["optimization"]["minimum_density"]
            if (not isinstance(initial_values, list) or
                    len(initial_values) != (nx - 1) * (ny - 1) or
                    not _finite_number(minimum_density) or
                    any(not _finite_number(value) or
                        not minimum_density <= value <= 1.0
                        for value in initial_values)):
                raise CaseConfigError(
                    "nested initial design must provide one bounded finite value per background cell"
                )

    reference = resolved["implicit_heat_reference"]
    if nested_optimization:
        # This first case-runner path supports a scalar source and homogeneous
        # exterior conditions only. The nested model's cut-cell map is capped
        # at 16384 active cells; the app repeats the exact active-map check.
        nested = resolved["implicit_heat_nested_optimization"]
        active_cell_cap = nested["maximum_active_cells"]
        if reference["source_samples_file"]:
            raise CaseConfigError(
                "sampled nested cut-heat optimization currently supports only a scalar source"
            )
        if (reference["dirichlet_box_boundary_tags"] or
                reference["dirichlet_box_boundary_values"] or
                reference["dirichlet_box_boundary_samples_files"]):
            raise CaseConfigError(
                "sampled nested cut-heat optimization currently does not support exterior box Dirichlet data"
            )

        # The model has one minimum density, conductivity floor, and SIMP
        # exponent. Keep the conventional optimization settings and shared
        # heat-material settings in agreement, accepting either field as the
        # source when the other was omitted.
        case_optimization = case.get("optimization", {})
        case_heat = case.get("implicit_heat_reference", {})
        setting_pairs = (
            ("minimum_density", "minimum_density"),
            ("minimum_conductivity_ratio", "minimum_conductivity_ratio"),
            ("penalty", "simp_exponent"),
        )
        for optimization_key, heat_key in setting_pairs:
            optimization_value = resolved["optimization"][optimization_key]
            heat_value = reference[heat_key]
            optimization_given = (
                isinstance(case_optimization, dict) and
                optimization_key in case_optimization
            )
            heat_given = (
                isinstance(case_heat, dict) and heat_key in case_heat
            )
            if optimization_given and heat_given and (
                    not _finite_number(optimization_value) or
                    not _finite_number(heat_value) or
                    optimization_value != heat_value):
                raise CaseConfigError(
                    f"optimization.{optimization_key} must equal "
                    f"implicit_heat_reference.{heat_key}"
                )
            if optimization_given:
                reference[heat_key] = optimization_value
            else:
                resolved["optimization"][optimization_key] = heat_value

        if resolved["optimization"]["material_interpolation"] != "SIMP":
            raise CaseConfigError(
                "sampled nested cut-heat optimization currently requires "
                "optimization.material_interpolation=SIMP"
            )
        if (not _finite_number(reference["density"]) or
                not reference["minimum_density"] <=
                reference["density"] <= 1.0):
            raise CaseConfigError(
                "implicit_heat_reference.density must be in [minimum_density, 1]"
            )

        optimization = resolved["optimization"]
        if (type(optimization["iterations"]) is not int or
                not 1 <= optimization["iterations"] <= 1000):
            raise CaseConfigError(
                "optimization.iterations must be an integer from 1 to 1000 in nested_density_optimization mode"
            )
        if not _finite_number(optimization["volume_fraction"]) or not (
                reference["minimum_density"] < optimization["volume_fraction"] <= 1.0):
            raise CaseConfigError(
                "optimization.volume_fraction must be above minimum_density and at most 1"
            )
        if not _finite_number(optimization["filter_radius"]) or optimization[
                "filter_radius"] < 0.0:
            raise CaseConfigError(
                "optimization.filter_radius must be finite and nonnegative"
            )
        if not _finite_number(optimization["move_limit"]) or not (
                0.0 < optimization["move_limit"] <= 1.0):
            raise CaseConfigError(
                "optimization.move_limit must be in (0, 1]"
            )
        if not _finite_number(optimization["change_tolerance"]) or not (
                0.0 <= optimization["change_tolerance"] < 1.0):
            raise CaseConfigError(
                "optimization.change_tolerance must be in [0, 1)"
            )
        if (not isinstance(resolved["outputs"]["directory"], str) or
                not resolved["outputs"]["directory"].strip()):
            raise CaseConfigError("outputs.directory must be a non-empty string")
    source_samples_file = reference["source_samples_file"]
    if not isinstance(source_samples_file, str):
        raise CaseConfigError(
            "implicit_heat_reference.source_samples_file must be a case-relative CSV path"
        )
    if source_samples_file:
        if Path(source_samples_file).is_absolute():
            raise CaseConfigError(
                "implicit_heat_reference.source_samples_file must be a case-relative CSV path"
            )
        source_samples_path = (case_path.parent / source_samples_file).resolve()
        try:
            if source_samples_path.stat().st_size > 1024 * 1024:
                raise CaseConfigError(
                    "implicit_heat_reference.source_samples_file must be at most 1 MiB"
                )
            source_content = source_samples_path.read_text(encoding="utf-8")
            if '"' in source_content:
                raise CaseConfigError(
                    "implicit_heat_reference.source_samples_file must not use quoted CSV fields"
                )
            source_rows = [
                [float(field) for field in row]
                for row in csv.reader(source_content.splitlines())
            ]
        except CaseConfigError:
            raise
        except (OSError, csv.Error, UnicodeError, ValueError) as error:
            raise CaseConfigError(
                f"cannot read implicit_heat_reference.source_samples_file: {error}"
            ) from error
        if len(source_rows) != ny or any(len(row) != nx for row in source_rows):
            raise CaseConfigError(
                "sampled heat source CSV must have mesh.ny rows and mesh.nx columns"
            )
        if any(not math.isfinite(value) or value < 0.0
               for row in source_rows for value in row):
            raise CaseConfigError(
                "sampled heat source CSV values must be finite and nonnegative"
            )
    for key in ("density", "minimum_density", "minimum_conductivity_ratio",
                "simp_exponent", "source", "nitsche_penalty", "ghost_penalty",
                "ssor_omega"):
        if not _finite_number(reference[key]):
            raise CaseConfigError(f"implicit_heat_reference.{key} must be finite")
    if (not 0.0 < reference["minimum_density"] <= 1.0 or
            not reference["minimum_density"] <= reference["density"] <= 1.0):
        raise CaseConfigError(
            "implicit_heat_reference.density must be in [minimum_density, 1]"
        )
    if not 0.0 < reference["minimum_conductivity_ratio"] <= 1.0:
        raise CaseConfigError(
            "implicit_heat_reference.minimum_conductivity_ratio must be in (0, 1]"
        )
    if reference["simp_exponent"] <= 0.0:
        raise CaseConfigError("implicit_heat_reference.simp_exponent must be positive")
    if reference["source"] <= 0.0:
        raise CaseConfigError(
            "implicit_heat_reference.source must be positive"
        )
    if reference["nitsche_penalty"] <= 0.0 or reference["ghost_penalty"] < 0.0:
        raise CaseConfigError(
            "implicit_heat_reference penalties must be positive (ghost penalty may be zero)"
        )
    if not 0.0 < reference["ssor_omega"] < 2.0:
        raise CaseConfigError(
            "implicit_heat_reference.ssor_omega must be in (0, 2)"
        )
    if (not isinstance(reference["preconditioner"], str) or
            reference["preconditioner"] not in {"ssor", "jacobi", "chebyshev"}):
        raise CaseConfigError(
            "implicit_heat_reference.preconditioner must be ssor, jacobi, or chebyshev"
        )
    degree = reference["chebyshev_degree"]
    if type(degree) is not int or not 1 <= degree <= 12:
        raise CaseConfigError(
            "implicit_heat_reference.chebyshev_degree must be an integer from 1 to 12"
        )
    box_tags = reference["dirichlet_box_boundary_tags"]
    valid_box_tags = {10, 11, 12, 13}
    if not isinstance(box_tags, list) or any(
            type(tag) is not int or tag not in valid_box_tags
            for tag in box_tags):
        raise CaseConfigError(
            "implicit_heat_reference.dirichlet_box_boundary_tags must be a list of canonical tags 10, 11, 12, and/or 13"
        )
    if len(set(box_tags)) != len(box_tags):
        raise CaseConfigError(
            "implicit_heat_reference.dirichlet_box_boundary_tags must not contain duplicates"
        )
    box_values = reference["dirichlet_box_boundary_values"]
    if not isinstance(box_values, dict):
        raise CaseConfigError(
            "implicit_heat_reference.dirichlet_box_boundary_values must be an object keyed by selected box tags"
        )
    for tag, value in box_values.items():
        if tag not in {str(valid_tag) for valid_tag in valid_box_tags}:
            raise CaseConfigError(
                "implicit_heat_reference.dirichlet_box_boundary_values keys must be canonical tags 10, 11, 12, or 13"
            )
        if int(tag) not in box_tags:
            raise CaseConfigError(
                "implicit_heat_reference.dirichlet_box_boundary_values keys must also appear in dirichlet_box_boundary_tags"
            )
        if not _finite_number(value):
            raise CaseConfigError(
                f"implicit_heat_reference.dirichlet_box_boundary_values.{tag} must be finite"
            )
    boundary_files = reference["dirichlet_box_boundary_samples_files"]
    if not isinstance(boundary_files, dict):
        raise CaseConfigError(
            "implicit_heat_reference.dirichlet_box_boundary_samples_files must be an object keyed by selected box tags"
        )
    for tag, boundary_file in boundary_files.items():
        if tag not in {str(valid_tag) for valid_tag in valid_box_tags}:
            raise CaseConfigError(
                "implicit_heat_reference.dirichlet_box_boundary_samples_files keys must be canonical tags 10, 11, 12, or 13"
            )
        if int(tag) not in box_tags:
            raise CaseConfigError(
                "implicit_heat_reference.dirichlet_box_boundary_samples_files keys must also appear in dirichlet_box_boundary_tags"
            )
        if tag in box_values:
            raise CaseConfigError(
                "implicit_heat_reference.dirichlet_box_boundary_samples_files keys cannot also appear in dirichlet_box_boundary_values"
            )
        if not isinstance(boundary_file, str) or not boundary_file:
            raise CaseConfigError(
                f"implicit_heat_reference.dirichlet_box_boundary_samples_files.{tag} must be a case-relative CSV path"
            )
        if Path(boundary_file).is_absolute():
            raise CaseConfigError(
                f"implicit_heat_reference.dirichlet_box_boundary_samples_files.{tag} must be a case-relative CSV path"
            )
        boundary_path = (case_path.parent / boundary_file).resolve()
        try:
            if boundary_path.stat().st_size > 1024 * 1024:
                raise CaseConfigError(
                    f"implicit_heat_reference.dirichlet_box_boundary_samples_files.{tag} must be at most 1 MiB"
                )
            boundary_content = boundary_path.read_text(encoding="utf-8")
            if '"' in boundary_content:
                raise CaseConfigError(
                    f"implicit_heat_reference.dirichlet_box_boundary_samples_files.{tag} must not use quoted CSV fields"
                )
            boundary_rows = [
                [float(field) for field in row]
                for row in csv.reader(boundary_content.splitlines())
            ]
        except CaseConfigError:
            raise
        except (OSError, csv.Error, UnicodeError, ValueError) as error:
            raise CaseConfigError(
                f"cannot read implicit_heat_reference.dirichlet_box_boundary_samples_files.{tag}: {error}"
            ) from error
        if len(boundary_rows) != ny or any(len(row) != nx for row in boundary_rows):
            raise CaseConfigError(
                f"exterior temperature CSV for tag {tag} must have mesh.ny rows and mesh.nx columns"
            )
        if any(not math.isfinite(value)
               for row in boundary_rows for value in row):
            raise CaseConfigError(
                f"exterior temperature CSV values for tag {tag} must be finite"
            )
    if mesh["refinement_level"] != 0:
        raise CaseConfigError(
            "sampled_level_set currently uses its supplied nodal grid without mesh refinement"
        )
    mesh["origin"] = [bounds[0], bounds[2]]
    mesh["width"] = bounds[1] - bounds[0]
    mesh["height"] = bounds[3] - bounds[2]
    mesh["effective_subdivisions"] = [nx - 1, ny - 1]
    mesh["active_cell_count"] = (nx - 1) * (ny - 1)
    return resolved


def _resolve_domain_regions(regions, physics, benchmark, formulation,
                            run_mode, dimension, mesh, optimizer,
                            design_filter, regularization_type, load_cases,
                            response_type, constraints):
    """Validate generated axis-aligned regions and snap them to mesh cells."""
    if not isinstance(regions, list):
        raise CaseConfigError("domain_regions must be an array")
    if not regions:
        return []
    heat_case = physics == "heat" and benchmark == "volume_to_sink"
    elasticity_case = physics == "elasticity" and benchmark == "cantilever"
    heat_2d = (heat_case and dimension == 2 and
               mesh["type"] == "generated_rectangle")
    heat_3d = (heat_case and dimension == 3 and
               mesh["type"] == "generated_box")
    elasticity_2d = (elasticity_case and dimension == 2 and
                     mesh["type"] == "generated_rectangle")
    elasticity_3d = (elasticity_case and dimension == 3 and
                     mesh["type"] == "generated_box")
    if (not (heat_2d or heat_3d or elasticity_2d or elasticity_3d) or
            formulation != "NAND" or run_mode != "optimization"):
        raise CaseConfigError(
            "domain_regions currently require generated 2D NAND heat "
            "volume_to_sink or elasticity cantilever optimization, or "
            "generated 3D NAND heat volume_to_sink or elasticity cantilever "
            "optimization"
        )
    if elasticity_2d:
        if response_type != "compliance":
            raise CaseConfigError(
                "elasticity domain_regions currently require the compliance "
                "objective"
            )
        if optimizer not in {"OC", "MMA", "GCMMA"}:
            raise CaseConfigError(
                "elasticity domain_regions currently support OC, MMA, or "
                "GCMMA optimization"
            )
        if (design_filter not in {"two_field_density", "three_field_projected"} or
                (design_filter == "three_field_projected" and optimizer == "GCMMA")):
            raise CaseConfigError(
                "elasticity domain_regions currently require "
                "density filtering, with OC or MMA for smooth projection"
            )
        if regularization_type != "none":
            raise CaseConfigError(
                "elasticity domain_regions currently require "
                "regularization_type=none"
            )
        if len(load_cases) > 1:
            raise CaseConfigError(
                "elasticity domain_regions currently support one cantilever "
                "load case"
            )
    if elasticity_3d:
        if response_type != "compliance":
            raise CaseConfigError(
                "3D elasticity domain_regions currently require the "
                "compliance objective"
            )
        if optimizer not in {"OC", "MMA"}:
            raise CaseConfigError(
                "3D elasticity domain_regions currently support OC or MMA "
                "optimization"
            )
        if design_filter != "two_field_density":
            raise CaseConfigError(
                "3D elasticity domain_regions currently require "
                "design_filter=two_field_density"
            )
        if regularization_type != "none":
            raise CaseConfigError(
                "3D elasticity domain_regions currently require "
                "regularization_type=none"
            )
        if len(load_cases) > 1:
            raise CaseConfigError(
                "3D elasticity domain_regions currently support one "
                "cantilever load case"
            )
    if heat_3d:
        if optimizer not in {"OC", "MMA"}:
            raise CaseConfigError(
                "3D heat domain_regions currently support OC or MMA "
                "optimization"
            )
        if design_filter != "two_field_density":
            raise CaseConfigError(
                "3D heat domain_regions currently require "
                "design_filter=two_field_density"
            )
        if regularization_type != "none":
            raise CaseConfigError(
                "3D heat domain_regions currently require "
                "regularization_type=none"
            )

    axes = ("x", "y", "z")[:dimension]
    counts = mesh["effective_subdivisions"][:dimension]
    origins = mesh["origin"][:dimension]
    extents = [mesh[key] for key in ("width", "height", "depth")[:dimension]]
    spacings = [extent / count for extent, count in zip(extents, counts)]
    extent_scale = max(extents)
    coordinate_scale = max(
        [abs(origin) for origin in origins] +
        [abs(origin + extent) for origin, extent in zip(origins, extents)] +
        [extent_scale]
    )
    coordinate_tolerance = max(
        1e-12 * extent_scale,
        32.0 * 2.220446049250313e-16 * coordinate_scale,
    )

    names = set()
    selected_boxes = []
    resolved = []
    roles = {"design", "nondesign_solid", "nondesign_void"}
    for index, region in enumerate(regions):
        label = f"domain_regions[{index}]"
        if (not isinstance(region, dict) or
                not {"name", "role", "bounds"} <= set(region) or
                set(region) - {"name", "role", "bounds", "material"}):
            raise CaseConfigError(
                f"{label} must contain name, role, bounds, and optionally material"
            )
        name = region["name"]
        if (not isinstance(name, str) or
                re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", name) is None or
                name in names):
            raise CaseConfigError(
                f"{label}.name must be unique and contain only letters, "
                "numbers, dot, underscore, and dash"
            )
        names.add(name)
        role = region["role"]
        if not isinstance(role, str) or role not in roles:
            raise CaseConfigError(
                f"{label}.role must be design, nondesign_solid, or "
                "nondesign_void"
            )
        bounds = region["bounds"]
        if not isinstance(bounds, dict) or set(bounds) != set(axes):
            raise CaseConfigError(
                f"{label}.bounds must contain exactly " +
                " and ".join(axes) + " intervals"
            )
        index_bounds = {}
        physical_bounds = {}
        for axis, origin, spacing, count, domain_extent in zip(
                axes, origins, spacings, counts, extents):
            interval = bounds[axis]
            if (not isinstance(interval, list) or len(interval) != 2 or
                    not all(_finite_number(value) for value in interval) or
                    interval[0] > interval[1]):
                raise CaseConfigError(
                    f"{label}.bounds.{axis} must be an ordered pair of "
                    "finite coordinates"
                )
            lower, upper = interval
            if lower == upper:
                raise CaseConfigError(f"{label} selects no mesh cells")
            if (lower < origin - coordinate_tolerance or
                    upper > origin + domain_extent + coordinate_tolerance):
                raise CaseConfigError(
                    f"{label}.bounds.{axis} must lie inside the physical mesh"
                )
            first = round((lower - origin) / spacing)
            last = round((upper - origin) / spacing)
            snapped_lower = origin + first * spacing
            snapped_upper = origin + last * spacing
            if (first < 0 or last > count or first >= last or
                    abs(lower - snapped_lower) > coordinate_tolerance or
                    abs(upper - snapped_upper) > coordinate_tolerance):
                raise CaseConfigError(
                    f"{label}.bounds.{axis} must align with generated mesh "
                    "cell faces"
                )
            index_bounds[axis] = (first, last)
            physical_bounds[axis] = [snapped_lower, snapped_upper]

        if any(all(index_bounds[axis][0] < old[axis][1] and
                       old[axis][0] < index_bounds[axis][1]
                       for axis in axes) for old in selected_boxes):
            raise CaseConfigError(
                f"{label} overlaps another domain region on selected cells"
            )
        if any(index_bounds[axis][0] >= index_bounds[axis][1]
               for axis in axes):
            raise CaseConfigError(f"{label} selects no mesh cells")
        selected_boxes.append(index_bounds)
        resolved.append({
            "name": name,
            "role": role,
            "bounds": physical_bounds,
            **({"material": region["material"]} if "material" in region else {}),
        })
    return resolved


def _resolve_gmsh_domain_regions(regions, mesh_info, refinement_level=0):
    """Map named Gmsh cell groups to a complete structured row-major role map."""
    if not isinstance(regions, list) or not regions:
        raise CaseConfigError(
            "Gmsh heat optimization requires domain_regions mapping every cell group"
        )
    code_by_role = {"design": 0, "nondesign_solid": 1, "nondesign_void": 2}
    # Missing Cartesian locations are cells removed from the imported domain,
    # not physical groups the input must name. Keep them as explicit voids in
    # the bounding-grid role map consumed by the structured importer.
    groups = {group for row in mesh_info["cells_yx"] for group in row
              if group is not None}
    mapped = {}
    names = set()
    resolved = []
    for index, region in enumerate(regions):
        label = f"domain_regions[{index}]"
        if (not isinstance(region, dict) or
                not {"name", "role", "physical_group"} <= set(region) or
                set(region) - {"name", "role", "physical_group", "material"}):
            raise CaseConfigError(
                f"{label} requires name, role, and physical_group, with optional material"
            )
        name = region["name"]
        if (not isinstance(name, str) or
                re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", name) is None or
                name in names):
            raise CaseConfigError(f"{label}.name must be unique and valid")
        names.add(name)
        role = region["role"]
        if not isinstance(role, str) or role not in code_by_role:
            raise CaseConfigError(
                f"{label}.role must be design, nondesign_solid, or nondesign_void"
            )
        group = region["physical_group"]
        if not isinstance(group, str) or group not in groups:
            raise CaseConfigError(
                f"{label}.physical_group must name a 2D domain group in the Gmsh mesh"
            )
        if group in mapped:
            raise CaseConfigError(
                f"Gmsh physical domain group {group!r} is assigned more than once"
            )
        mapped[group] = role
        resolved.append(dict(region))
    if set(mapped) != groups:
        missing = sorted(groups - set(mapped))
        extra = sorted(set(mapped) - groups)
        raise CaseConfigError(
            "Gmsh domain groups must all map to exactly one design role; "
            f"unmapped={missing}, unknown={extra}"
        )
    base_roles = [code_by_role[mapped[group]] if group is not None else 2
                  for row in mesh_info["cells_yx"] for group in row]
    scale = 1 << refinement_level
    base_nx, base_ny = mesh_info["nx"], mesh_info["ny"]
    nx, ny = base_nx * scale, base_ny * scale
    roles = [base_roles[(y // scale) * base_nx + x // scale]
             for y in range(ny) for x in range(nx)]
    if not roles or 0 not in roles:
        raise CaseConfigError("Gmsh domain roles must leave at least one design cell")
    if len(roles) != len(base_roles) * scale * scale:
        raise CaseConfigError("Gmsh structured role map has an invalid cell count")
    return resolved, roles


def bracket_filtered_volume(mesh, optimization, values=None):
    """Evaluate the design-row volume fraction with fixed columns in H."""
    roles = mesh["domain_role_codes_yx"]
    nx, ny = mesh["effective_subdivisions"][:2]
    dx, dy = mesh["cell_spacing"]
    radius = optimization["filter_radius"]
    floor = optimization["minimum_density"]
    rx = math.ceil(min(nx, radius/dx))
    ry = math.ceil(min(ny, radius/dy))
    cells = {}
    variables = iter(values) if values is not None else None
    for x, y in mesh["active_cells_xy"]:
        code = roles[y*nx+x]
        cells[x, y] = (1. if code == 1 else
                       (next(variables) if code == 0 and variables is not None else floor))
    rows, neighbors = [], 0
    for x, y in cells:
        if roles[y*nx+x] != 0:
            continue
        total = material = 0.
        for j in range(max(0, y-ry), min(ny, y+ry+1)):
            for i in range(max(0, x-rx), min(nx, x+rx+1)):
                weight = radius - math.hypot((i-x)*dx, (j-y)*dy)
                if weight > 0 and (i, j) in cells:
                    neighbors += 1
                    if neighbors > 10_000_000:
                        raise CaseConfigError("Gmsh filter exceeds point-filter capacity")
                    total += weight
                    material += weight*cells[i, j]
        rows.append(material/total)
    return math.fsum(rows)/len(rows)


def _gmsh_heat_material_regions(mesh, mesh_info, regions):
    """Represent named material groups as cell-aligned horizontal rectangles."""
    by_group = {region["physical_group"]: region for region in regions}
    nx, ny = mesh_info["nx"], mesh_info["ny"]
    ox, oy = mesh["origin"]
    dx, dy = mesh["width"] / nx, mesh["height"] / ny
    result = []
    for y, row in enumerate(mesh_info["cells_yx"]):
        x = 0
        while x < nx:
            group = row[x]
            end = x + 1
            while end < nx and row[end] == group:
                end += 1
            region = by_group.get(group, {})
            if "material" in region:
                result.append(dict(name=f"material-row-{y}-{x}", role=region["role"],
                    material=region["material"],
                    bounds={"x": [ox + x*dx, ox + end*dx],
                            "y": [oy + y*dy, oy + (y+1)*dy]}))
            x = end
    return result


ALLOWED_FIELDS = set(DEFAULTS) | {"name"}
NESTED_FIELDS = {
    "mesh", "material", "load", "optimization", "response", "outputs",
    "discretization", "implicit_heat_reference",
    "implicit_heat_nested_optimization", "implicit_elasticity_reference",
    "solver_options", "realization",
}


def _validate_l_bracket_stress_3d_pilot(case, resolved):
    """Validate the deliberately narrow, fixed-geometry 3D stress pilot."""
    allowed = {
        "mesh": {"type", "nx", "ny", "nz", "origin", "width", "height", "depth"},
        "material": {"young_modulus", "poisson_ratio"},
        "load": {"vertical_resultant", "aggregation", "objective_case", "cases"},
        "discretization": {"polynomial_degree"},
        "optimization": {"volume_fraction", "iterations", "filter_radius",
                         "move_limit", "design_filter", "material_interpolation",
                         "penalty", "minimum_density", "minimum_stiffness_ratio",
                         "initial_design_file", "stationarity_tolerance", "stationarity_metric"},
        "response": {"type", "ks_parameter", "aggregation"},
        "solver_options": {"relative_tolerance", "maximum_iterations"},
        "realization": {"enabled", "threshold", "solid_refinement_level"},
        "outputs": {"directory", "density_field"},
    }
    top = {"name", "schema_version", "physics", "benchmark", "formulation",
           "dimension", "optimizer", "linear_solver", "operator_representation",
           "backend", "constraints"} | set(allowed)
    if set(case) - top:
        raise CaseConfigError("unsupported 3D L-bracket pilot settings: " +
                              ", ".join(sorted(set(case) - top)))
    for section, fields in allowed.items():
        if set(case.get(section, {})) - fields:
            raise CaseConfigError(f"unsupported 3D L-bracket pilot {section} settings")
    fixed = {
        "physics": "elasticity", "dimension": 3, "formulation": "NAND",
        "optimizer": "MMA",
    }
    for key, value in fixed.items():
        if resolved[key] != value:
            raise CaseConfigError(f"3D L-bracket pilot requires {key}={value}")
    operator = resolved["operator_representation"]
    if not ((operator == "assembled" and
             resolved["linear_solver"] == "SparseDirectUMFPACK" and
             resolved["backend"] == "serial") or
            (operator == "matrix_free" and resolved["linear_solver"] == "CGJacobi" and
             resolved["backend"] in {"serial", "cuda"})):
        raise CaseConfigError("3D L-bracket pilot requires assembled Serial direct "
                              "or portable matrix_free CGJacobi")
    solver = resolved["solver_options"]
    if "maximum_iterations" not in case.get("solver_options", {}):
        solver["maximum_iterations"] = 10000
    if (not _finite_number(solver["relative_tolerance"]) or
            not 0 < solver["relative_tolerance"] < 1 or
            type(solver["maximum_iterations"]) is not int or
            not 0 < solver["maximum_iterations"] <= 1000000):
        raise CaseConfigError("invalid 3D L-bracket solver options")
    mesh = resolved["mesh"]
    n, nz = mesh["nx"], mesh["nz"]
    if (mesh["type"] != "generated_box" or type(n) is not int or n not in (20, 40, 60)
            or mesh["ny"] != n or type(nz) is not int or not 1 <= nz <= 6
            or [mesh[k] for k in ("width", "height", "depth")] != [1., 1., .2]
            or mesh["origin"] not in ([0., 0.], [0., 0., 0.])
            or n*n*nz > 21600):
        raise CaseConfigError("3D L-bracket pilot requires a 1×1×0.2 box, "
                              "nx=ny=20, 40 or 60 and 1–6 depth cells within 21600 box cells")
    opt = resolved["optimization"]
    metric = opt["stationarity_metric"]
    if metric not in (None, "unit_step_projection") or (metric is not None and opt["stationarity_tolerance"] is None):
        raise CaseConfigError("3D bracket stationarity_metric requires a tolerance and must be unit_step_projection")
    tolerance = opt["stationarity_tolerance"]
    if tolerance is not None and (not _finite_number(tolerance) or not 0 < tolerance < 1):
        raise CaseConfigError("3D bracket stationarity_tolerance must be in (0, 1)")
    initial_file = case.get("optimization", {}).get("initial_design_file")
    if initial_file is not None and (not isinstance(initial_file, str) or
            not initial_file or Path(initial_file).is_absolute()):
        raise CaseConfigError("3D bracket initial_design_file must be a case-relative CSV path")
    stress_types = ("ks_maximum_von_mises_stress",
                    "ks_maximum_principal_stress", "ks_minimum_principal_stress")
    response = resolved["response"]
    stress_objective = response["type"] in stress_types
    if stress_objective:
        supplied = case.get("response", {})
        if (set(supplied) != {"type", "ks_parameter", "aggregation"} or
                not _finite_number(supplied["ks_parameter"]) or supplied["ks_parameter"] <= 0 or
                supplied["aggregation"] not in ("conservative_maximum", "volume_normalized_log_mean_exp")):
            raise CaseConfigError("3D stress objective requires positive ks_parameter and aggregation")
    elif response["type"] != "compliance" or set(case.get("response", {})) - {"type"}:
        raise CaseConfigError("3D bracket objective must be compliance or a KS stress")
    if (resolved["material"]["young_modulus"] != 1. or
            resolved["material"]["poisson_ratio"] != .25 or
            (not resolved["load"]["cases"] and resolved["load"]["vertical_resultant"] != -1.) or
            resolved["discretization"]["polynomial_degree"] != 1 or
            opt["design_filter"] != "two_field_density" or
            opt["material_interpolation"] != "SIMP" or opt["penalty"] != 3. or
            opt["minimum_density"] != .001 or opt["minimum_stiffness_ratio"] != .001):
        raise CaseConfigError("3D L-bracket pilot requires unit modulus, nu=0.25, "
                              "Q1 and fixed SIMP, with a unit downward resultant for unnamed loads")
    solid = resolved["realization"]
    level = solid["solid_refinement_level"]
    if (type(solid["enabled"]) is not bool or not _finite_number(solid["threshold"])
            or not 0 < solid["threshold"] <= 1):
        raise CaseConfigError("3D L-bracket realization requires boolean enabled and threshold in (0,1]")
    if (type(level) is not int or level not in (0, 1) or
            n * (1 << level) > 60 or nz * (1 << level) > 6):
        raise CaseConfigError("3D L-bracket solid refinement exceeds the 60×60×6 pilot")
    if (type(opt["iterations"]) is not int or not 1 <= opt["iterations"] <= 200
            or not _finite_number(opt["volume_fraction"]) or not .001 < opt["volume_fraction"] < 1
            or not _finite_number(opt["filter_radius"]) or opt["filter_radius"] < 0
            or not _finite_number(opt["move_limit"]) or not 0 < opt["move_limit"] <= 1):
        raise CaseConfigError("invalid 3D L-bracket pilot optimization settings")
    limits = resolved["constraints"]
    if not isinstance(limits, list):
        raise CaseConfigError("constraints must be an array")
    volume_types = ("volume", "volume_fraction", "total_volume", "total_volume_fraction")
    bounds = [item for item in limits if isinstance(item, dict) and item.get("type") in volume_types]
    seen = set()
    for bound in bounds:
        kind = bound["type"]
        if (kind in seen or set(bound) != {"type", "upper_bound"} or
                not _finite_number(bound["upper_bound"]) or bound["upper_bound"] <= 0 or
                (kind.endswith("fraction") and bound["upper_bound"] > 1)):
            raise CaseConfigError("volume bounds require unique types and positive finite upper_bound")
        seen.add(kind)
        fraction = bound["upper_bound"] if kind.endswith("fraction") else bound["upper_bound"] / .128
        opt["volume_fraction"] = min(opt["volume_fraction"], fraction)
    if opt["volume_fraction"] <= .001:
        raise CaseConfigError("3D L-bracket volume bound is below the minimum density")
    resolved["volume_constraints"] = bounds
    limits = resolved["constraints"] = [item for item in limits if item not in bounds]
    scoped = bool(resolved["load"]["cases"])
    if scoped:
        loads = resolved["load"]["cases"]
        if (set(case.get("load", {})) != {"aggregation", "objective_case", "cases"} or
                resolved["load"]["aggregation"] != "single" or len(loads) != 2 or
                any(not isinstance(load, dict) or set(load) != {"name", "resultant"} or
                    not isinstance(load["name"], str) or
                    re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", load["name"]) is None or
                    not isinstance(load["resultant"], list) or len(load["resultant"]) != 3 or
                    not all(_finite_number(v) for v in load["resultant"]) or
                    not any(load["resultant"]) for load in loads)):
            raise CaseConfigError("3D scoped bracket requires two named resultant vectors and a single objective")
        names = [load["name"] for load in loads]
        primary = resolved["load"]["objective_case"]
        if len(set(names)) != 2 or primary not in names:
            raise CaseConfigError("3D scoped bracket requires a unique named objective load")
        if stress_objective or solid["enabled"] or len(limits) != 2:
            raise CaseConfigError("3D scoped bracket requires compliance, stress and displacement bounds without realization")
        stress = next((c for c in limits if isinstance(c, dict) and c.get("type") in stress_types), None)
        displacement = next((c for c in limits if isinstance(c, dict) and c.get("type") == "displacement_magnitude"), None)
        if (stress is None or displacement is None or stress.get("load_case") != primary or
                displacement.get("load_case") != next(n for n in names if n != primary) or
                set(displacement) != {"type", "point", "upper_bound", "scale", "load_case"} or
                not _finite_number(displacement["upper_bound"]) or displacement["upper_bound"] <= 0 or
                not _finite_number(displacement["scale"]) or displacement["scale"] <= 0 or
                not isinstance(displacement["point"], dict) or set(displacement["point"]) != {"x", "y", "z"}):
            raise CaseConfigError("3D scoped stress and displacement must select distinct loads and positive bounds")
        point = displacement["point"]
        if (not all(_finite_number(point[k]) for k in ("x", "y", "z")) or
                not 0 <= point["z"] <= .2 or not 0 <= point["x"] <= 1 or
                not 0 <= point["y"] <= 1 or (point["x"] > .4 and point["y"] > .4)):
            raise CaseConfigError("3D bracket displacement point must lie in the bracket")
        stress = dict(stress)
        stress.pop("load_case")
        resolved["constraints"] = limits = [stress, displacement]
    elif set(case.get("load", {})) - {"vertical_resultant"}:
        raise CaseConfigError("unnamed 3D bracket load requires only vertical_resultant")
    if stress_objective and limits != []:
        raise CaseConfigError("3D stress objective uses only the implicit volume bound")
    if not stress_objective and (not isinstance(limits, list) or len(limits) != (2 if scoped else 1) or
            not isinstance(limits[0], dict)):
        raise CaseConfigError(
            "3D L-bracket pilot requires one positive KS stress bound")
    if stress_objective:
        if resolved["outputs"]["density_field"] not in ("final", "none"):
            raise CaseConfigError("3D L-bracket pilot density_field must be final or none")
        if not isinstance(resolved["outputs"]["directory"], str) or not resolved["outputs"]["directory"]:
            raise CaseConfigError("outputs.directory must be a nonempty string")
        resolved["mesh"]["effective_subdivisions"] = [n, n, nz]
        return resolved
    bound_key = ("lower_bound" if limits[0].get("type") ==
                 "ks_minimum_principal_stress" else "upper_bound")
    stress_fields = {"type", bound_key, "scale", "ks_parameter"}
    if "aggregation" in limits[0]:
        if limits[0]["aggregation"] not in ("conservative_maximum", "volume_normalized_log_mean_exp"):
            raise CaseConfigError(
                "3D L-bracket aggregation must be conservative_maximum or volume_normalized_log_mean_exp")
        stress_fields.add("aggregation")
    if (set(limits[0]) != stress_fields or limits[0]["type"] not in stress_types or
            not _finite_number(limits[0][bound_key]) or
            (limits[0]["type"] == stress_types[0] and limits[0][bound_key] <= 0) or
            any(not _finite_number(limits[0][key]) or limits[0][key] <= 0
                for key in ("scale", "ks_parameter"))):
        raise CaseConfigError("3D L-bracket pilot requires one finite KS stress bound "
                              "and positive scale and KS parameter")
    if resolved["outputs"]["density_field"] not in ("final", "none"):
        raise CaseConfigError("3D L-bracket pilot density_field must be final or none")
    if not isinstance(resolved["outputs"]["directory"], str) or not resolved["outputs"]["directory"]:
        raise CaseConfigError("outputs.directory must be a nonempty string")
    if scoped:
        resolved["constraints"][0]["load_case"] = primary
    resolved["mesh"]["effective_subdivisions"] = [n, n, nz]
    return resolved


COMPONENT_SECTIONS = {"mesh", "material", "load", "response", "optimization",
                      "domain_regions", "constraints"}
COMPONENT_PATH_FIELDS = {"file", "samples_file", "sampled_source", "sampled_body_force", "initial_design_file",
                         "source_samples_file"}


def _merge_component_values(base, override):
    if isinstance(base, dict) and isinstance(override, dict):
        result = deepcopy(base)
        for key, value in override.items():
            result[key] = _merge_component_values(result[key], value) if key in result else deepcopy(value)
        return result
    return deepcopy(override)


def _resolve_case_components(case, case_path):
    """Expand section files before ordinary case validation."""
    references = case.get("components", [])
    if not isinstance(references, list) or any(not isinstance(p, str) or not p.strip()
                                               for p in references):
        raise CaseConfigError("components must be a list of relative file paths")
    result = {k: deepcopy(v) for k, v in case.items() if k != "components"}
    sections = set()

    def rebase(value, directory, key=""):
        if isinstance(value, dict):
            return {k: rebase(v, directory, k) for k, v in value.items()}
        if isinstance(value, list):
            return [rebase(v, directory) for v in value]
        if key in COMPONENT_PATH_FIELDS and isinstance(value, str) and value:
            if Path(value).is_absolute():
                raise CaseConfigError(f"component {key} must be a relative path")
            return os.path.relpath((directory / value).resolve(), case_path.parent)
        return value

    for reference in references:
        if Path(reference).is_absolute():
            raise CaseConfigError("component paths must be relative to the case file")
        component_path = (case_path.parent / reference).resolve()
        try:
            component = json.loads(component_path.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError) as error:
            raise CaseConfigError(f"cannot read component {reference}: {error}") from error
        if not isinstance(component, dict) or set(component) != {"section", "values"}:
            raise CaseConfigError("component must contain exactly section and values")
        section = component["section"]
        if not isinstance(section, str) or section not in COMPONENT_SECTIONS:
            raise CaseConfigError("unsupported component section")
        if section in sections:
            raise CaseConfigError(f"duplicate component section: {section}")
        sections.add(section)
        value = rebase(component["values"], component_path.parent)
        result[section] = (_merge_component_values(value, result[section])
                           if section in result else value)
    return result


def load_case(path):
    """Return a validated case with defaults resolved into its values."""
    case_path = Path(path).resolve()
    try:
        case = json.loads(case_path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as error:
        raise CaseConfigError(f"cannot read case file: {error}") from error

    if not isinstance(case, dict):
        raise CaseConfigError("case must be a JSON object")
    if "components" in case:
        case = _resolve_case_components(case, case_path)
    if case.get("benchmark") in ("local_heat_transfer", "local_elasticity_transfer", "local_heat_transfer_3d", "local_elasticity_transfer_3d"):
        from local_transfer_case import validate_local_transfer_case
        try:
            return validate_local_transfer_case(case)
        except ValueError as error:
            raise CaseConfigError(str(error)) from error
    unknown_fields = set(case) - ALLOWED_FIELDS
    if unknown_fields:
        raise CaseConfigError(f"unknown field(s): {', '.join(sorted(unknown_fields))}")
    resolved = deepcopy(DEFAULTS)
    resolved.update({key: value for key, value in case.items() if key not in NESTED_FIELDS})
    for section in NESTED_FIELDS:
        if section in case:
            if not isinstance(case[section], dict):
                raise CaseConfigError(f"{section} must be an object")
            unknown_nested = set(case[section]) - set(DEFAULTS[section])
            if section == "response" and case.get("benchmark") in (
                    "l_bracket_stress_3d_pilot", "l_bracket"):
                unknown_nested -= {"ks_parameter", "aggregation"}
            if section == "response" and case.get("physics") == "heat" and \
                    case[section].get("type") == "ks_maximum_temperature":
                unknown_nested.discard("ks_parameter")
            if unknown_nested:
                raise CaseConfigError(
                    f"unknown {section} field(s): {', '.join(sorted(unknown_nested))}"
                )
            resolved[section].update(case[section])
            if section == "load" and "patch" in case[section]:
                if not isinstance(case[section]["patch"], dict):
                    raise CaseConfigError("load.patch must be an object")
                unknown_patch = set(case[section]["patch"]) - set(
                    DEFAULTS["load"]["patch"]
                )
                if unknown_patch:
                    raise CaseConfigError(
                        "unknown load.patch field(s): "
                        + ", ".join(sorted(unknown_patch))
                    )
                resolved["load"]["patch"] = {
                    **DEFAULTS["load"]["patch"], **case[section]["patch"]
                }
            if section == "load" and "cases" in case[section]:
                if (not isinstance(case[section]["cases"], list) or
                        len(case[section]["cases"]) < 2):
                    raise CaseConfigError(
                        "load.cases must be an array containing at least two cases"
                    )
                resolved["load"]["cases"] = case[section]["cases"]
            if section == "load" and "sink" in case[section]:
                if not isinstance(case[section]["sink"], dict):
                    raise CaseConfigError("load.sink must be an object")
                unknown_sink = set(case[section]["sink"]) - set(
                    DEFAULTS["load"]["sink"]
                )
                if unknown_sink:
                    raise CaseConfigError(
                        "unknown load.sink field(s): "
                        + ", ".join(sorted(unknown_sink))
                    )
                resolved["load"]["sink"] = {
                    **DEFAULTS["load"]["sink"], **case[section]["sink"]
                }
            if section == "load" and "sinks" in case[section]:
                resolved["load"]["sinks"] = case[section]["sinks"]
            if section == "load" and "sink_patch_3d" in case[section]:
                patch = case[section]["sink_patch_3d"]
                if not isinstance(patch, dict) or set(patch) != {"face", "ranges"}:
                    raise CaseConfigError(
                        "load.sink_patch_3d must contain face and ranges"
                    )
                if not isinstance(patch["ranges"], dict):
                    raise CaseConfigError("load.sink_patch_3d.ranges must be an object")
                resolved["load"]["sink_patch_3d"] = {
                    "face": patch["face"],
                    "ranges": {**DEFAULTS["load"]["sink_patch_3d"]["ranges"],
                               **patch["ranges"]},
                }
            if section == "response" and "region" in case[section]:
                if not isinstance(case[section]["region"], dict):
                    raise CaseConfigError("response.region must be an object")
                unknown_region = set(case[section]["region"]) - set(
                    DEFAULTS["response"]["region"]
                )
                if unknown_region:
                    raise CaseConfigError(
                        "unknown response.region field(s): "
                        + ", ".join(sorted(unknown_region))
                    )
                resolved["response"]["region"] = {
                    **DEFAULTS["response"]["region"],
                    **case[section]["region"],
                }
    if ("optimization" in case and
            case["optimization"].get("design_filter") == "identity" and
            "filter_radius" not in case["optimization"]):
        resolved["optimization"]["filter_radius"] = 0.0
    if not isinstance(resolved.get("name"), str) or not resolved["name"].strip():
        raise CaseConfigError("name must be a non-empty string")
    if re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", resolved["name"]) is None:
        raise CaseConfigError("name may contain only letters, numbers, dot, underscore, and dash")
    if resolved["schema_version"] != 1:
        raise CaseConfigError("schema_version must be 1")
    projected = resolved["optimization"]["projection_mode"] == "robust_three_field"
    if "projection_field" in case.get("outputs", {}):
        if (not projected or resolved["outputs"]["projection_field"] not in
                ("eroded", "intermediate", "dilated")):
            raise CaseConfigError("outputs.projection_field requires robust_three_field "
                                  "and eroded, intermediate or dilated")
    elif projected:
        resolved["outputs"]["projection_field"] = "intermediate"
    if resolved["benchmark"] == "l_bracket_stress_3d_pilot":
        return _validate_l_bracket_stress_3d_pilot(case, resolved)
    if resolved["optimization"]["stationarity_metric"] is not None:
        raise CaseConfigError("optimization.stationarity_metric requires the 3D L-bracket pilot")
    if resolved["optimization"]["stationarity_tolerance"] is not None:
        tolerance = resolved["optimization"]["stationarity_tolerance"]
        if (resolved["benchmark"] != "l_bracket" or resolved["dimension"] != 2 or
                resolved["mesh"]["type"] != "gmsh" or not _finite_number(tolerance) or
                not 0 < tolerance < 1):
            raise CaseConfigError("optimization.stationarity_tolerance requires a Gmsh 2D "
                                  "or pilot 3D L-bracket and a value in (0, 1)")
    if resolved["physics"] not in {"elasticity", "heat"}:
        raise CaseConfigError("physics must be elasticity or heat")
    if resolved["physics"] == "heat" and "benchmark" not in case:
        resolved["benchmark"] = "volume_to_sink"
    if resolved["optimization"]["penalty_final"] is None:
        resolved["optimization"]["penalty_final"] = resolved["optimization"]["penalty"]
    if resolved["optimization"]["ramp_parameter_final"] is None:
        resolved["optimization"]["ramp_parameter_final"] = resolved["optimization"]["ramp_parameter"]
    if resolved["optimization"]["projection_beta_final"] is None:
        resolved["optimization"]["projection_beta_final"] = resolved["optimization"]["projection_beta"]
    if resolved["optimization"]["regularization_weight_final"] is None:
        resolved["optimization"]["regularization_weight_final"] = resolved["optimization"]["regularization_weight"]
    if resolved["mesh"]["type"] == "sampled_level_set":
        if (resolved["physics"] == "heat" and resolved["benchmark"] in {
                "implicit_heat_reference", "implicit_heat_nested_optimization"
        }):
            return _validate_implicit_heat_reference(case, resolved, case_path)
        if resolved["physics"] == "elasticity" and resolved["benchmark"] == "implicit_elasticity_reference":
            return _validate_implicit_elasticity_reference(case, resolved, case_path)
        raise CaseConfigError(
            "sampled_level_set requires an explicitly supported heat or elasticity reference/optimization benchmark"
        )
    if resolved["benchmark"] == "implicit_heat_reference":
        return _validate_implicit_heat_reference(case, resolved, case_path)
    supported_benchmarks = (
        {"cantilever", "mbb_half", "mbb_full", "l_bracket"} if resolved["physics"] == "elasticity"
        else {"volume_to_sink", "uniform_square_center_sink"}
    )
    if resolved["benchmark"] not in supported_benchmarks:
        raise CaseConfigError(
            f"benchmark for {resolved['physics']} must be one of "
            + ", ".join(sorted(supported_benchmarks))
        )
    if resolved["formulation"] not in {"NAND", "SAND"}:
        raise CaseConfigError("formulation must be NAND or SAND")
    capabilities = optimizer_capabilities(resolved["optimizer"])
    if resolved["formulation"] not in capabilities["formulations"]:
        raise CaseConfigError(
            f"optimizer {resolved['optimizer']} does not support "
            f"formulation={resolved['formulation']}; supported formulations: "
            + ", ".join(sorted(capabilities["formulations"]))
        )
    opt = resolved["optimization"]
    if resolved["optimizer"] == "SAND_SQP":
        supported_sand_problem = (
            resolved["physics"] == "heat" and
            resolved["benchmark"] == "volume_to_sink"
        ) or (
            resolved["physics"] == "elasticity" and
            resolved["benchmark"] == "cantilever"
        )
        if (not supported_sand_problem or
                resolved["dimension"] != 2 or
                resolved["mesh"]["type"] != "generated_rectangle" or
                resolved["formulation"] != "SAND" or
                resolved["discretization"]["polynomial_degree"] != 1 or
                resolved["backend"] != "serial"):
            raise CaseConfigError(
                "SAND_SQP currently supports only 2D Q1 heat volume_to_sink "
                "SAND and plane-strain elasticity cantilever cases on Serial"
            )
        expected_response = (
            "thermal_compliance" if resolved["physics"] == "heat"
            else "compliance"
        )
        response_type = case.get("response", {}).get("type", expected_response)
        if response_type != expected_response:
            raise CaseConfigError(
                f"SAND_SQP currently supports only {expected_response} "
                "objective for the selected physics"
            )
        if resolved["run_mode"] != "optimization":
            raise CaseConfigError(
                "SAND_SQP currently supports optimization run_mode only"
            )
        sand_constraints = resolved["constraints"]
        if resolved["physics"] == "heat" and sand_constraints:
            if (not isinstance(sand_constraints, list) or
                    len(sand_constraints) != 1 or
                    not isinstance(sand_constraints[0], dict) or
                    sand_constraints[0].get("type") != "mean_temperature"):
                raise CaseConfigError(
                    "SAND_SQP supports the volume inequality and at most one "
                    "mean_temperature upper-bound constraint"
                )
        load = resolved["load"]
        if resolved["physics"] == "heat" and (
                load["cases"] or load["source_regions"] or
                load["sampled_source"] is not None):
            raise CaseConfigError(
                "SAND_SQP currently supports only the default single heat source"
            )
        if (resolved["physics"] == "heat" and
                resolved["formulation"] == "SAND" and load["sinks"]):
            raise CaseConfigError(
                "multiple heat sinks currently require NAND"
            )
        if resolved["physics"] == "elasticity":
            if sand_constraints and (
                    not isinstance(sand_constraints, list) or
                    len(sand_constraints) != 1 or
                    not isinstance(sand_constraints[0], dict) or
                    sand_constraints[0].get("type") !=
                    "ks_maximum_von_mises_stress"):
                raise CaseConfigError(
                    "elasticity SAND_SQP supports the volume inequality and at most one KS maximum-stress constraint"
                )
            if (load["cases"] and sand_constraints):
                raise CaseConfigError(
                    "elasticity SAND_SQP multi-load cases currently support volume-only optimization"
                )
            if (resolved["domain_regions"] or
                    resolved["discretization"]["kinematics"] != "plane_strain" or
                    resolved["outputs"]["report_maximum_von_mises_stress"]):
                raise CaseConfigError(
                    "elasticity SAND_SQP currently requires a plane-strain cantilever, "
                    "no domain regions, and no stress reporting"
                )
        sand_filter = opt["design_filter"]
        if (sand_filter != "identity" and
                not (resolved["physics"] == "elasticity" and
                     sand_filter == "two_field_density")):
            raise CaseConfigError(
                "SAND_SQP supports identity mapping, or two_field_density "
                "for elasticity"
            )
        if opt["material_interpolation"] != "SIMP":
            raise CaseConfigError("SAND_SQP currently supports SIMP only")
        if (sand_filter == "two_field_density" and
                opt["filter_storage"] != "csr"):
            raise CaseConfigError(
                "elasticity SAND_SQP density filtering currently requires filter_storage=csr"
            )
        if opt["regularization_type"] != "none":
            raise CaseConfigError("SAND_SQP currently does not support regularization")
    if resolved["optimizer"] == "GCMMA":
        supported_problem = (
            (resolved["physics"] == "elasticity" and
             resolved["benchmark"] == "cantilever" and
             resolved["response"]["type"] == "compliance") or
            (resolved["physics"] == "heat" and
             resolved["benchmark"] == "volume_to_sink" and
             resolved["response"]["type"] == "thermal_compliance")
        )
        if (not supported_problem or resolved["dimension"] != 2 or
                resolved["formulation"] != "NAND"):
            raise CaseConfigError(
                "GCMMA currently supports 2D elasticity cantilever compliance and 2D heat volume-to-sink thermal-compliance NAND cases"
            )
        if opt["design_filter"] not in {"identity", "two_field_density"}:
            raise CaseConfigError(
                "GCMMA currently requires identity or two_field_density mapping; "
                "sensitivity filtering and projection are unsupported"
            )
        if opt["regularization_type"] != "none":
            raise CaseConfigError(
                "GCMMA currently does not support density regularization"
            )
        if opt["material_interpolation"] == "SIMP":
            if (not _finite_number(opt["penalty"]) or
                    not _finite_number(opt["penalty_final"]) or
                    opt["penalty"] < 1.0 or opt["penalty_final"] < 1.0):
                raise CaseConfigError(
                    "GCMMA SIMP gradients currently require penalty and "
                    "penalty_final >= 1"
                )
        elif opt["material_interpolation"] == "RAMP":
            if (not _finite_number(opt["ramp_parameter"]) or
                    not _finite_number(opt["ramp_parameter_final"]) or
                    opt["ramp_parameter"] < 0.0 or
                    opt["ramp_parameter_final"] < 0.0):
                raise CaseConfigError(
                    "GCMMA RAMP gradients currently require nonnegative finite parameters"
                )
        else:
            raise CaseConfigError(
                "GCMMA supports differentiable SIMP or RAMP interpolation only"
            )
    if resolved["optimizer"] == "ESO":
        supported_problem = (
            resolved["physics"] == "elasticity" and
            resolved["dimension"] == 2 and
            resolved["benchmark"] == "cantilever" and
            resolved["formulation"] == "NAND" and
            resolved["response"]["type"] == "compliance" and
            resolved["run_mode"] == "optimization" and
            resolved["mesh"]["type"] == "generated_rectangle" and
            not resolved["domain_regions"]
        )
        if not supported_problem or resolved["load"]["cases"]:
            raise CaseConfigError(
                "ESO currently supports only single-load 2D NAND elasticity cantilever compliance optimization"
            )
        if opt["design_filter"] not in {"identity", "one_field_sensitivity"}:
            raise CaseConfigError(
                "ESO currently requires identity or one_field_sensitivity design mapping"
            )
        linear_interpolation = (
            (opt["material_interpolation"] == "SIMP" and
             opt["penalty"] == 1.0 and opt["penalty_final"] == 1.0) or
            (opt["material_interpolation"] == "RAMP" and
             opt["ramp_parameter"] == 0.0 and
             opt["ramp_parameter_final"] == 0.0)
        )
        if (opt["minimum_density"] != 0.0 or
                opt["regularization_type"] != "none" or
                opt["design_filter"] == "three_field_projected" or
                not linear_interpolation):
            raise CaseConfigError(
                "ESO currently requires binary linear SIMP/RAMP with minimum_density=0, no projection, and no regularization"
            )
        if opt["change_tolerance"] != 0.0:
            raise CaseConfigError(
                "ESO stops at the discrete target volume or update cap; change_tolerance must be zero"
            )
    if resolved["optimizer"] in {"BESO", "BESO_CONNECTED"}:
        if (resolved["physics"] not in capabilities["supported_physics"] or
                resolved["dimension"] not in capabilities["dimensions"] or
                resolved["benchmark"] not in capabilities["benchmarks"] or
                resolved["load"]["cases"] or
                resolved["response"]["type"] != "compliance"):
            raise CaseConfigError(
                "BESO variants currently support only single-load compliance optimization "
                "for 2D elasticity cantilevers"
            )
        linear_interpolation = (
            (opt["material_interpolation"] == "SIMP" and
             opt["penalty"] == 1.0 and opt["penalty_final"] == 1.0) or
            (opt["material_interpolation"] == "RAMP" and
             opt["ramp_parameter"] == 0.0 and
             opt["ramp_parameter_final"] == 0.0)
        )
        if (opt["design_filter"] not in {"identity", "one_field_sensitivity"} or
                opt["regularization_type"] != "none" or
                opt["minimum_density"] != 0.0 or not linear_interpolation):
            raise CaseConfigError(
                "BESO variants currently require identity or one_field_sensitivity mapping, "
                "no regularization, minimum_density=0, and linear SIMP (p=1) "
                "or linear RAMP (q=0)"
            )
        if opt["change_tolerance"] != 0.0:
            raise CaseConfigError(
                "BESO variants currently use a fixed iteration budget; change_tolerance must be zero"
            )
        if opt["beso_initialization"] not in {"full", "connected_random"}:
            raise CaseConfigError(
                "optimization.beso_initialization must be full or connected_random"
            )
        if (type(opt["beso_initial_seed"]) is not int or
                not 0 <= opt["beso_initial_seed"] <= 1_000_000):
            raise CaseConfigError(
                "optimization.beso_initial_seed must be an integer in [0, 1000000]"
            )
        if (opt["beso_initialization"] == "connected_random" and
                resolved["optimizer"] != "BESO_CONNECTED"):
            raise CaseConfigError(
                "optimization.beso_initialization=connected_random requires BESO_CONNECTED"
            )
        if (opt["beso_initialization"] == "full" and
                opt["beso_initial_seed"] != 0):
            raise CaseConfigError(
                "optimization.beso_initial_seed must be 0 for full initialization"
            )
        for key in ("beso_rate_decay_iterations", "beso_stability_window",
                    "beso_swap_tabu_updates"):
            if type(opt[key]) is not int or opt[key] < 0:
                raise CaseConfigError(f"optimization.{key} must be a non-negative integer")
        width_cells = opt["beso_maximum_member_width_cells"]
        width_penalty = opt["beso_maximum_member_width_penalty"]
        if type(width_cells) is not int or width_cells < 0:
            raise CaseConfigError(
                "optimization.beso_maximum_member_width_cells must be a non-negative integer"
            )
        if (not _finite_number(width_penalty) or width_penalty < 0.0 or
                width_penalty > 10.0 or
                ((width_cells == 0) != (width_penalty == 0.0))):
            raise CaseConfigError(
                "optimization BESO maximum-width control requires a positive cell width "
                "and penalty in (0, 10], or both controls disabled"
            )
        if width_cells > 0 and resolved["optimizer"] != "BESO_CONNECTED":
            raise CaseConfigError(
                "optimization.beso_maximum_member_width_cells currently requires BESO_CONNECTED"
            )
        local_radius = opt["beso_local_volume_radius_cells"]
        if type(local_radius) is not int or local_radius < 0:
            raise CaseConfigError(
                "optimization.beso_local_volume_radius_cells must be a non-negative integer"
            )
        for key in ("beso_local_volume_max_fraction",
                    "beso_local_volume_dual_step",
                    "beso_local_volume_multiplier_cap",
                    "beso_local_volume_ks_tolerance"):
            if not _finite_number(opt[key]):
                raise CaseConfigError(f"optimization.{key} must be finite")
        if not (0.0 < opt["beso_local_volume_max_fraction"] < 1.0 and
                opt["beso_local_volume_dual_step"] > 0.0 and
                opt["beso_local_volume_multiplier_cap"] > 0.0 and
                0.0 < opt["beso_local_volume_ks_tolerance"] < 1.0):
            raise CaseConfigError("invalid connected-BESO local-volume controls")
        if local_radius > 0 and resolved["optimizer"] != "BESO_CONNECTED":
            raise CaseConfigError(
                "optimization.beso_local_volume_radius_cells currently requires BESO_CONNECTED"
            )
        if local_radius > 0 and width_penalty > 0.0:
            raise CaseConfigError(
                "the BESO local-volume constraint and experimental width penalty cannot be combined"
            )
        candidate_reanalysis_count = opt["beso_candidate_reanalysis_count"]
        if (type(candidate_reanalysis_count) is not int or
                candidate_reanalysis_count < 0 or candidate_reanalysis_count > 8):
            raise CaseConfigError(
                "optimization.beso_candidate_reanalysis_count must be an integer in [0, 8]"
            )
        candidate_state_count = opt["beso_candidate_reanalysis_state_count"]
        if (type(candidate_state_count) is not int or
                candidate_state_count < 1 or candidate_state_count > 8):
            raise CaseConfigError(
                "optimization.beso_candidate_reanalysis_state_count must be an integer in [1, 8]"
            )
        candidate_state_interval = opt["beso_candidate_reanalysis_state_interval"]
        if (type(candidate_state_interval) is not int or
                candidate_state_interval < 1 or candidate_state_interval > 1000):
            raise CaseConfigError(
                "optimization.beso_candidate_reanalysis_state_interval must be an integer in [1, 1000]"
            )
        if (candidate_reanalysis_count == 0 and candidate_state_count != 1):
            raise CaseConfigError(
                "optimization.beso_candidate_reanalysis_state_count must be 1 when candidate reanalysis is disabled"
            )
        candidate_cg_iterations = opt["beso_candidate_reanalysis_cg_iterations"]
        if (type(candidate_cg_iterations) is not int or
                candidate_cg_iterations < 1 or candidate_cg_iterations > 1000):
            raise CaseConfigError(
                "optimization.beso_candidate_reanalysis_cg_iterations must be an integer in [1, 1000]"
            )
        if (candidate_reanalysis_count == 0 and candidate_cg_iterations != 40):
            raise CaseConfigError(
                "optimization.beso_candidate_reanalysis_cg_iterations must be 40 when candidate reanalysis is disabled"
            )
        if (candidate_reanalysis_count > 0 and
                resolved["optimizer"] != "BESO_CONNECTED"):
            raise CaseConfigError(
                "optimization.beso_candidate_reanalysis_count currently requires BESO_CONNECTED"
            )
        if (candidate_reanalysis_count > 0 and
                (resolved["operator_representation"] != "assembled" or
                 resolved["discretization"]["polynomial_degree"] != 1)):
            raise CaseConfigError(
                "BESO candidate finite-variation diagnostics currently require assembled Q1"
            )
        if (candidate_reanalysis_count > 0 and
                (local_radius > 0 or width_penalty > 0.0)):
            raise CaseConfigError(
                "BESO direct-swap reanalysis cannot be combined with the experimental local-width controls"
            )
        if opt["beso_rate_decay_iterations"] == 1:
            raise CaseConfigError("optimization.beso_rate_decay_iterations must be zero or at least 2")
        if (not _finite_number(opt["beso_final_evolutionary_rate"]) or
                opt["beso_final_evolutionary_rate"] <= 0.0 or
                (opt["beso_rate_decay_iterations"] > 0 and
                 opt["beso_final_evolutionary_rate"] > min(opt["move_limit"], 0.02))):
            raise CaseConfigError(
                "optimization.beso_final_evolutionary_rate must be positive and, when rate decay is enabled, no greater than min(move_limit, 0.02)"
            )
        if (not _finite_number(opt["beso_volume_evolution_rate"]) or
                opt["beso_volume_evolution_rate"] < 0.0 or
                opt["beso_volume_evolution_rate"] >= 1.0):
            raise CaseConfigError(
                "optimization.beso_volume_evolution_rate must be in [0, 1)"
            )
        if (not _finite_number(opt["beso_maximum_addition_ratio"]) or
                opt["beso_maximum_addition_ratio"] <= 0.0 or
                opt["beso_maximum_addition_ratio"] > 1.0):
            raise CaseConfigError(
                "optimization.beso_maximum_addition_ratio must be in (0, 1]"
            )
        if (not _finite_number(opt["beso_swap_budget_ratio"]) or
                opt["beso_swap_budget_ratio"] < 0.0 or
                opt["beso_swap_budget_ratio"] > 1.0):
            raise CaseConfigError(
                "optimization.beso_swap_budget_ratio must be in [0, 1]"
            )
        if opt["beso_volume_evolution_rate"] > 0.0:
            if (opt["beso_rate_decay_iterations"] != 0 or
                    opt["beso_swap_budget_ratio"] <= 0.0 or
                    opt["beso_volume_evolution_rate"] > min(opt["move_limit"], 0.02)):
                raise CaseConfigError(
                    "volume-evolving BESO requires a swap_budget_ratio, no rate-decay schedule, and volume_evolution_rate <= min(move_limit, 0.02)"
                )
    elif (opt["beso_rate_decay_iterations"] != 0 or
          opt["beso_stability_window"] != 0 or
          opt["beso_final_evolutionary_rate"] != 0.005 or
          opt["beso_volume_evolution_rate"] != 0.0 or
          opt["beso_maximum_addition_ratio"] != 0.02 or
          opt["beso_swap_budget_ratio"] != 0.0 or
          opt["beso_swap_tabu_updates"] != 0 or
          opt["beso_maximum_member_width_cells"] != 0 or
          opt["beso_maximum_member_width_penalty"] != 0.0 or
          opt["beso_local_volume_radius_cells"] != 0 or
          opt["beso_candidate_reanalysis_count"] != 0 or
          opt["beso_candidate_reanalysis_state_count"] != 1 or
          opt["beso_candidate_reanalysis_state_interval"] != 10 or
          opt["beso_candidate_reanalysis_cg_iterations"] != 40 or
          opt["beso_initialization"] != "full" or
          opt["beso_initial_seed"] != 0):
        raise CaseConfigError("BESO evolution settings are available only for BESO cantilever cases")
    if type(resolved["dimension"]) is not int or resolved["dimension"] not in {2, 3}:
        raise CaseConfigError("dimension must be 2 or 3")
    if "origin" not in case.get("mesh", {}):
        # Resolve the origin only after dimension is known so its schema is
        # dimension-appropriate: [x, y] in 2D and [x, y, z] in 3D.
        resolved["mesh"]["origin"] = [0.0] * resolved["dimension"]
    if (resolved["dimension"] == 3 and resolved["physics"] == "elasticity" and
            resolved["benchmark"] in {"mbb_half", "mbb_full"}):
        raise CaseConfigError("3D MBB elasticity is not implemented yet")
    source_regions = resolved["load"]["source_regions"]
    dependent_source = resolved["load"]["design_dependent_source"]
    if not isinstance(dependent_source, bool):
        raise CaseConfigError("load.design_dependent_source must be boolean")
    if dependent_source and not (
            resolved["physics"] == "heat" and resolved["dimension"] == 3 and
            resolved["benchmark"] == "volume_to_sink" and
            resolved["formulation"] == "NAND" and
            resolved["optimizer"] == "MMA" and
            resolved["response"]["type"] == "mean_temperature" and
            not resolved["constraints"] and not resolved["realization"]["enabled"] and
            resolved["discretization"]["polynomial_degree"] == 1 and
            not source_regions and not resolved["load"]["cases"] and
            not resolved["load"]["boundary_fluxes"] and
            resolved["load"]["sampled_source"] is None):
        raise CaseConfigError(
            "design-dependent source requires a single 3D NAND MMA mean-temperature "
            "case without additional sources or fluxes")
    if not isinstance(source_regions, list):
        raise CaseConfigError("load.source_regions must be a list")
    if source_regions and resolved["physics"] != "heat":
        raise CaseConfigError("load.source_regions are supported for heat only")
    sampled_source = resolved["load"]["sampled_source"]
    _validate_sampled_source(
        sampled_source, case_path, "load.sampled_source", resolved["dimension"],
        resolved["physics"], resolved["mesh"]["type"], source_regions,
    )
    axes = ("x", "y", "z")[:resolved["dimension"]]
    region_names = set()
    for index, source_region in enumerate(source_regions):
        label = f"load.source_regions[{index}]"
        if not isinstance(source_region, dict) or set(source_region) != {
            "name", "bounds", "intensity"
        }:
            raise CaseConfigError(
                f"{label} must contain exactly name, bounds, and intensity"
            )
        name = source_region["name"]
        if not isinstance(name, str) or not name.strip() or name in region_names:
            raise CaseConfigError(
                f"{label}.name must be non-empty and unique"
            )
        region_names.add(name)
        if (not _finite_number(source_region["intensity"]) or
                source_region["intensity"] <= 0.0):
            raise CaseConfigError(f"{label}.intensity must be positive and finite")
        bounds = source_region["bounds"]
        if not isinstance(bounds, dict) or set(bounds) != set(axes):
            raise CaseConfigError(
                f"{label}.bounds must contain exactly the axes {', '.join(axes)}"
            )
        for axis in axes:
            interval = bounds[axis]
            if (not isinstance(interval, list) or len(interval) != 2 or
                    not all(_finite_number(value) for value in interval) or
                    not 0.0 <= interval[0] < interval[1] <= 1.0):
                raise CaseConfigError(
                    f"{label}.bounds.{axis} must be an ordered interval inside [0, 1]"
                )
    if sampled_source is not None and "__sampled_grid" in region_names:
        raise CaseConfigError(
            "load.source_regions may not use the reserved name __sampled_grid"
        )
    if (resolved["physics"] == "heat" and
            resolved["benchmark"] == "uniform_square_center_sink" and
            resolved["dimension"] != 2):
        raise CaseConfigError(
            "uniform_square_center_sink is supported in 2D only"
        )
    explicit_sink = "sink" in case.get("load", {})
    explicit_sinks = "sinks" in case.get("load", {})
    if explicit_sink and explicit_sinks:
        raise CaseConfigError("use either load.sink or load.sinks, not both")
    if explicit_sink:
        sink = resolved["load"]["sink"]
        if resolved["physics"] != "heat" or resolved["dimension"] != 2:
            raise CaseConfigError("load.sink is supported for 2D heat cases only")
        if (not _finite_number(sink["center_y"]) or
                not _finite_number(sink["width_y"]) or
                not 0.0 < sink["width_y"] <= 1.0 or
                not 0.5 * sink["width_y"] <= sink["center_y"] <=
                1.0 - 0.5 * sink["width_y"]):
            raise CaseConfigError("load.sink must be an interval contained in the left edge")
    if explicit_sinks:
        sinks = resolved["load"]["sinks"]
        if resolved["physics"] != "heat" or resolved["dimension"] != 2:
            raise CaseConfigError("load.sinks is supported for 2D heat cases only")
        if not isinstance(sinks, list) or len(sinks) < 2:
            raise CaseConfigError("load.sinks must contain at least two patches")
        # Do not expose DEFAULTS.load.sink as if it were also active in the
        # resolved case. The nonempty list is the selected sink definition.
        resolved["load"]["sink"] = None
        intervals = []
        for index, sink in enumerate(sinks):
            label = f"load.sinks[{index}]"
            if not isinstance(sink, dict) or set(sink) != {"center_y", "width_y"}:
                raise CaseConfigError(
                    f"{label} must contain exactly center_y and width_y"
                )
            center = sink["center_y"]
            width = sink["width_y"]
            if (not _finite_number(center) or not _finite_number(width) or
                    not 0.0 < width <= 1.0 or
                    not 0.5 * width <= center <= 1.0 - 0.5 * width):
                raise CaseConfigError(
                    f"{label} must be a finite interval contained in the left edge"
                )
            intervals.append((center - 0.5 * width,
                              center + 0.5 * width))
        intervals.sort()
        if any(intervals[i][0] < intervals[i - 1][1]
               for i in range(1, len(intervals))):
            raise CaseConfigError("load.sinks intervals must not overlap")
        sinks = sorted(sinks, key=lambda item:
                       item["center_y"] - 0.5 * item["width_y"])
        resolved["load"]["sinks"] = sinks
        base_ny = resolved["mesh"]["ny"]
        refinement = resolved["mesh"]["refinement_level"]
        if type(base_ny) is int and base_ny > 0 and type(refinement) is int and refinement >= 0:
            ny = base_ny * (2 ** refinement)
            selected_rows = set()
            for lower, upper in sorted(intervals):
                rows = [row for row in range(ny)
                        if lower <= (row + 0.5) / ny <= upper]
                if not rows:
                    rows = [min(ny - 1,
                                 int(0.5 * (lower + upper) * ny))]
                if selected_rows.intersection(rows):
                    raise CaseConfigError(
                        "load.sinks must map to distinct left-edge mesh face rows"
                    )
                selected_rows.update(rows)
        if (resolved["benchmark"] == "uniform_square_center_sink" and
                any(upper - lower >= 1.0 for lower, upper in intervals)):
            raise CaseConfigError(
                "uniform_square_center_sink requires a finite sink interval inside the edge"
            )
    if "sink_patch_3d" in case.get("load", {}):
        patch = resolved["load"]["sink_patch_3d"]
        if resolved["physics"] != "heat" or resolved["dimension"] != 3:
            raise CaseConfigError("load.sink_patch_3d is supported for 3D heat cases only")
        if patch["face"] != "x_min":
            raise CaseConfigError("load.sink_patch_3d.face must be x_min")
        if set(patch["ranges"]) != {"y", "z"}:
            raise CaseConfigError("load.sink_patch_3d.ranges must contain y and z")
        for axis in ("y", "z"):
            interval = patch["ranges"][axis]
            if (not isinstance(interval, list) or len(interval) != 2 or
                    not all(_finite_number(value) for value in interval) or
                    not 0.0 <= interval[0] < interval[1] <= 1.0):
                raise CaseConfigError(
                    f"load.sink_patch_3d.ranges.{axis} must be ordered inside [0, 1]"
                )
    if resolved["operator"] not in {"symmetric", "nonsymmetric"}:
        raise CaseConfigError("operator must be symmetric or nonsymmetric")
    supported_linear_solvers = {
        "SparseDirectUMFPACK", "CG", "CGJacobi", "CGSSOR", "CGMG"
    }
    if resolved["linear_solver"] not in supported_linear_solvers:
        raise CaseConfigError(
            "linear_solver must be one of " + ", ".join(sorted(supported_linear_solvers))
        )
    if resolved["linear_solver"].startswith("CG") and resolved["operator"] != "symmetric":
        raise CaseConfigError("CG requires a symmetric operator")
    if resolved["operator_representation"] not in {
        "assembled", "matrix_free", "matrix_free_cpu", "matrix_free_portable"
    }:
        raise CaseConfigError(
            "operator_representation must be assembled, matrix_free, matrix_free_cpu, or matrix_free_portable"
        )
    if resolved["operator_representation"] == "matrix_free_portable":
        portable_physics = (
            resolved["physics"] == "heat" or
            (resolved["physics"] == "elasticity" and
             ((resolved["benchmark"] == "l_bracket" and
               resolved["dimension"] == 2 and resolved["mesh"]["type"] == "gmsh") or
              (resolved["benchmark"] == "cantilever" and
               (resolved["dimension"] == 3 or
                resolved["discretization"]["kinematics"] == "plane_strain"))))
        )
        if (not portable_physics or resolved["dimension"] not in (2, 3) or
                resolved["discretization"]["polynomial_degree"] != 1 or
                resolved["formulation"] != "NAND" or
                resolved["linear_solver"] not in {"CG", "CGJacobi"} or
                resolved["preconditioner"] != "automatic"):
            raise CaseConfigError("matrix_free_portable requires 2D or 3D Q1 NAND heat "
                                  "or supported cantilever or imported bracket elasticity, "
                                  "CG or CGJacobi, and automatic preconditioning")
    if resolved["operator_representation"] == "matrix_free_cpu":
        native_matrix_free_supported = (
            resolved["physics"] == "elasticity"
            and resolved["dimension"] in (2, 3)
            and resolved["benchmark"] == "cantilever"
        )
        if not native_matrix_free_supported:
            raise CaseConfigError(
                "matrix_free_cpu is supported for elasticity cantilevers only"
            )
        if resolved["linear_solver"] not in {"CG", "CGJacobi", "CGMG"}:
            raise CaseConfigError(
                "matrix_free_cpu requires CG, CGJacobi, or CGMG"
            )
        if resolved["backend"] != "serial":
            raise CaseConfigError("matrix_free_cpu requires the serial backend")
        if resolved["linear_solver"] == "CGMG":
            nx = resolved["mesh"]["nx"]
            ny = resolved["mesh"]["ny"]
            nz = resolved["mesh"]["nz"]
            if (nx != 2 * ny or ny < 2 or ny & (ny - 1) or
                    (resolved["dimension"] == 3 and nz != ny)):
                raise CaseConfigError(
                    "CGMG requires matrix_free_cpu with nx=2*ny, power-of-two ny >= 2, "
                    "and nz=ny in 3D"
                )
    elif resolved["linear_solver"] == "CGMG":
        raise CaseConfigError("CGMG requires the matrix_free_cpu operator representation")
    if resolved["operator_representation"] == "matrix_free":
        matrix_free_supported = (
            resolved["physics"] == "heat"
            or (
                resolved["physics"] == "elasticity"
                and (resolved["benchmark"] == "cantilever" or
                     (resolved["benchmark"] == "l_bracket" and
                      resolved["mesh"]["type"] == "gmsh"))
            )
        )
        if not matrix_free_supported:
            raise CaseConfigError(
                "matrix_free is supported for heat, elasticity cantilever, and Gmsh L-brackets"
            )
        if resolved["linear_solver"] not in {"CG", "CGJacobi"}:
            raise CaseConfigError(
                "matrix_free currently requires CG or CGJacobi"
            )
    preconditioner = resolved["preconditioner"]
    if preconditioner not in {
        "automatic", "none", "jacobi", "geometric_multigrid"
    }:
        raise CaseConfigError(
            "preconditioner must be automatic, none, jacobi, or geometric_multigrid"
        )
    if preconditioner != "automatic":
        if not (resolved["physics"] == "heat" and
                resolved["dimension"] == 2 and
                resolved["operator_representation"] == "matrix_free" and
                resolved["linear_solver"] == "CG"):
            raise CaseConfigError(
                "explicit preconditioners currently require 2D matrix-free heat with CG"
            )
        if preconditioner == "geometric_multigrid":
            mesh = resolved["mesh"]
            nx, ny = mesh["nx"], mesh["ny"]
            degree = resolved["discretization"]["polynomial_degree"]
            if (mesh["type"] != "generated_rectangle" or degree != 1 or
                    ny < 2 or ny & (ny - 1) or nx != 2 * ny):
                raise CaseConfigError(
                    "geometric_multigrid requires generated 2D Q1 heat with nx=2*ny and power-of-two ny >= 2"
                )
    degree = resolved["discretization"]["polynomial_degree"]
    if type(degree) is not int or degree not in {1, 2}:
        raise CaseConfigError(
            "discretization.polynomial_degree must be 1 or 2"
        )
    if resolved["benchmark"] in {"mbb_half", "mbb_full"}:
        if case.get("discretization", {}).get("kinematics", "plane_stress") != "plane_stress":
            raise CaseConfigError("MBB elasticity requires plane_stress kinematics")
        resolved["discretization"]["kinematics"] = "plane_stress"
    kinematics = resolved["discretization"]["kinematics"]
    if (resolved["physics"] == "elasticity" and
            resolved["dimension"] == 2 and
            kinematics not in {"plane_strain", "plane_stress"}):
        raise CaseConfigError(
            "discretization.kinematics for 2D elasticity must be plane_strain or plane_stress"
        )
    if (resolved["physics"] == "elasticity" and resolved["dimension"] == 2 and
            resolved["mesh"]["type"] == "generated_rectangle" and
            resolved["benchmark"] not in {"mbb_half", "mbb_full"} and
            kinematics == "plane_stress"):
        raise CaseConfigError(
            "generated 2D elasticity currently supports plane_strain only; "
            "plane_stress requires MBB or a supported Gmsh case"
        )
    if (resolved["physics"] == "elasticity" and
            resolved["dimension"] == 3 and
            kinematics != DEFAULTS["discretization"]["kinematics"]):
        raise CaseConfigError(
            "discretization.kinematics is only applicable to 2D elasticity"
        )
    if (resolved["physics"] != "elasticity" and
            kinematics != DEFAULTS["discretization"]["kinematics"]):
        raise CaseConfigError(
            "discretization.kinematics is supported only for elasticity"
        )
    q2_case_supported = (
        (resolved["physics"] == "heat" and
         resolved["dimension"] in {2, 3} and
         resolved["benchmark"] in {"volume_to_sink", "uniform_square_center_sink"} and
         (resolved["response"]["type"] == "thermal_compliance" or
          "response" not in case)) or
        (resolved["physics"] == "elasticity" and
         ((resolved["dimension"] == 2 and
           resolved["benchmark"] in {"cantilever", "mbb_half", "mbb_full"}) or
          (resolved["dimension"] == 3 and
           resolved["benchmark"] == "cantilever")))
    )
    q2_matrix_free_case = (
        resolved["operator_representation"] == "matrix_free" and
        ((resolved["physics"] == "heat" and
          resolved["benchmark"] == "volume_to_sink") or
         (resolved["physics"] == "elasticity" and
          resolved["benchmark"] == "cantilever"))
    )
    if degree == 2 and not (
        q2_case_supported and
        (resolved["operator_representation"] == "assembled" or
         q2_matrix_free_case)
    ):
        raise CaseConfigError(
            "polynomial degree 2 supports assembled heat/elasticity cases and matrix_free volume-to-sink heat or cantilever elasticity; matrix_free_cpu remains Q1-only"
        )
    solver_options = resolved["solver_options"]
    if not _finite_number(solver_options["relative_tolerance"]) or not (
        0.0 < solver_options["relative_tolerance"] < 1.0
    ):
        raise CaseConfigError("solver_options.relative_tolerance must be in (0, 1)")
    if type(solver_options["maximum_iterations"]) is not int or (
        solver_options["maximum_iterations"] <= 0
    ):
        raise CaseConfigError(
            "solver_options.maximum_iterations must be a positive integer"
        )
    if resolved["backend"] not in {"serial", "cuda"}:
        raise CaseConfigError("backend must be serial or cuda")

    constraints = resolved["constraints"]
    if not isinstance(constraints, list):
        raise CaseConfigError("constraints must be an array")
    volume_types = ("volume", "volume_fraction", "total_volume", "total_volume_fraction")
    volume_bounds = [item for item in constraints if isinstance(item, dict)
                     and item.get("type") in volume_types]
    if volume_bounds:
        dimension = resolved["dimension"]
        mesh = resolved["mesh"]
        bracket = (dimension == 2 and mesh["type"] == "gmsh" and
                   resolved["physics"] == "elasticity" and resolved["benchmark"] == "l_bracket")
        gmsh_heat = (dimension == 2 and mesh["type"] == "gmsh" and
                     resolved["physics"] == "heat" and resolved["benchmark"] == "volume_to_sink")
        if (not (bracket or gmsh_heat) and (dimension not in (2, 3) or mesh["type"] !=
                ("generated_rectangle" if dimension == 2 else "generated_box"))):
            raise CaseConfigError("volume bounds require a generated or supported structured Gmsh domain")
        seen = set()
        for bound in volume_bounds:
            kind = bound["type"]
            if (kind in seen or set(bound) != {"type", "upper_bound"} or
                    not _finite_number(bound["upper_bound"]) or bound["upper_bound"] <= 0 or
                    (kind.endswith("fraction") and bound["upper_bound"] > 1)):
                raise CaseConfigError("volume bounds require unique types and positive finite upper_bound")
            seen.add(kind)
        resolved["volume_constraints"] = volume_bounds
        resolved["constraints"] = [item for item in constraints if item not in volume_bounds]

    if resolved["dimension"] == 3 and resolved["physics"] == "elasticity":
        constraints = resolved["constraints"]
        requested = [item for item in constraints if isinstance(item, dict) and
                     item.get("type") in ("displacement_projection", "displacement_magnitude")]
        stresses = [item for item in constraints if isinstance(item, dict) and
                    item.get("type") == "ks_maximum_von_mises_stress"]
        if requested:
            opt = resolved["optimization"]
            if not (len(requested) == 1 and len(stresses) <= 1 and
                    len(constraints) == 1 + len(stresses) and resolved["response"]["type"] == "compliance"
                    and resolved["benchmark"] == "cantilever"
                    and resolved["mesh"]["type"] == "generated_box"
                    and resolved["formulation"] == "NAND" and resolved["optimizer"] == "MMA"
                    and resolved["operator_representation"] in {"assembled", "matrix_free_portable"}
                    and opt["design_filter"] == "two_field_density"
                    and opt["projection_mode"] == "single" and opt["regularization_type"] == "none"
                    and opt["material_interpolation"] == "SIMP"
                    and opt["penalty_continuation_iterations"] == 0
                    and resolved["run_mode"] == "optimization"
                    and (not resolved["load"]["cases"] or
                         (resolved["load"]["aggregation"] == "single" and
                          isinstance(requested[0].get("load_case"), str) and
                          any(isinstance(load, dict) and load.get("name") == requested[0]["load_case"]
                              for load in resolved["load"]["cases"])))
                    and not resolved["domain_regions"]
                    and not resolved["material_table"] and resolved["load"]["sampled_body_force"] is None):
                raise CaseConfigError("3D displacement constraints require a generated MMA cantilever "
                                      "with fixed SIMP and a valid named load when using multiple loads")
            spec = requested[0]
            magnitude = spec["type"] == "displacement_magnitude"
            fields = {"type", "point", "scale", "upper_bound"} | (set() if magnitude else {"direction"})
            if resolved["load"]["cases"]:
                fields.add("load_case")
            if (set(spec) != fields or not isinstance(spec["point"], dict) or
                    set(spec["point"]) != {"x", "y", "z"} or
                    any(not _finite_number(v) or not 0 <= v <= 1 for v in spec["point"].values()) or
                    not _finite_number(spec["scale"]) or spec["scale"] <= 0 or
                    not _finite_number(spec["upper_bound"]) or (magnitude and spec["upper_bound"] < 0)):
                raise CaseConfigError("invalid 3D displacement constraint point, scale or bound")
            if not magnitude:
                direction = spec["direction"]
                if (not isinstance(direction, list) or len(direction) != 3 or
                        any(not _finite_number(v) for v in direction) or
                        not math.isfinite(math.hypot(*direction)) or math.hypot(*direction) == 0):
                    raise CaseConfigError("3D displacement direction must be finite and nonzero")
            resolved["displacement_constraint_3d"] = spec
            if stresses:
                stress = stresses[0]
                required = {"type", "upper_bound", "scale", "ks_parameter", "load_case"}
                if not (resolved["load"]["cases"] and set(stress) <= required | {"region", "sampling"}
                        and required <= set(stress)
                        and stress.get("sampling", "cell_centers") == "cell_centers"
                        and all(_finite_number(stress[k]) and stress[k] > 0
                                for k in ("upper_bound", "scale", "ks_parameter"))
                        and any(load["name"] == stress["load_case"] for load in resolved["load"]["cases"])):
                    raise CaseConfigError("invalid named 3D stress constraint")
                region = stress.get("region", [0., 1., 0., 1., 0., 1.])
                if (not isinstance(region, list) or len(region) != 6 or
                        any(not _finite_number(v) for v in region) or
                        any(not 0 <= region[i] < region[i+1] <= 1 for i in (0, 2, 4))):
                    raise CaseConfigError("invalid 3D stress sampling region")
                resolved["stress_constraint_3d"] = dict(stress, region=region, sampling="cell_centers")
            resolved["constraints"] = []

    if resolved["physics"] == "heat" and "response" not in case:
        resolved["response"]["type"] = "thermal_compliance"
    response = resolved["response"]
    supported_responses = (
        {"compliance", "displacement_projection", "displacement_magnitude"} if resolved["physics"] == "elasticity"
        else {"thermal_compliance", "mean_temperature", "ks_maximum_temperature"}
    )
    if response["type"] == "ks_maximum_temperature":
        if not (resolved["physics"] == "heat" and resolved["benchmark"] == "volume_to_sink"
                and resolved["mesh"]["type"] in ("generated_rectangle", "generated_box")
                and resolved["formulation"] == "NAND" and resolved["optimizer"] == "MMA"
                and resolved["run_mode"] == "optimization"
                and resolved["discretization"]["polynomial_degree"] == 1
                and not resolved["constraints"] and not resolved["load"]["cases"]
                and not resolved["domain_regions"] and not resolved["material_table"]
                and _finite_number(response.get("ks_parameter")) and response["ks_parameter"] > 0):
            raise CaseConfigError("KS temperature objective requires a positive ks_parameter "
                                  "and a single-load generated Q1 heat MMA/NAND case")
    bracket_stress_objective = (
        resolved["physics"] == "elasticity" and resolved["benchmark"] == "l_bracket"
        and resolved["mesh"]["type"] == "gmsh"
        and resolved["discretization"]["kinematics"] == "plane_stress"
        and response["type"] in ("ks_maximum_von_mises_stress",
                                  "ks_maximum_principal_stress", "ks_minimum_principal_stress"))
    if bracket_stress_objective:
        supplied = case.get("response", {})
        if (set(supplied) != {"type", "ks_parameter", "aggregation"} or
                not _finite_number(supplied["ks_parameter"]) or supplied["ks_parameter"] <= 0 or
                supplied["aggregation"] not in ("conservative_maximum", "volume_normalized_log_mean_exp") or
                resolved["constraints"]):
            raise CaseConfigError("2D bracket stress objective requires positive ks_parameter, "
                                  "aggregation and no additional response constraints")
        supported_responses.add(response["type"])
    if response["type"] not in supported_responses:
        raise CaseConfigError(
            f"response.type for {resolved['physics']} must be one of "
            + ", ".join(sorted(supported_responses))
        )
    if response["type"] in ("displacement_projection", "displacement_magnitude") and resolved["dimension"] == 3:
        opt = resolved["optimization"]
        if not (resolved["benchmark"] == "cantilever" and resolved["mesh"]["type"] == "generated_box"
                and resolved["formulation"] == "NAND" and resolved["optimizer"] == "MMA"
                and resolved["operator_representation"] in {"assembled", "matrix_free_portable"}
                and opt["design_filter"] == "two_field_density" and opt["projection_mode"] == "single"
                and opt["regularization_type"] == "none" and opt["material_interpolation"] == "SIMP"
                and opt["penalty_continuation_iterations"] == 0
                and opt["initial_design_file"] is None and resolved["run_mode"] == "optimization"
                and not resolved["constraints"] and not resolved["load"]["cases"]
                and not resolved["domain_regions"] and not resolved["material_table"]
                and resolved["load"]["sampled_body_force"] is None):
            raise CaseConfigError("3D displacement objectives require a single-load generated MMA "
                                  "cantilever with fixed SIMP and density filtering")
        key = "magnitude" if response["type"] == "displacement_magnitude" else "projection"
        spec = response[key]
        fields = {"point", "scale"} | ({"direction"} if key == "projection" else set())
        if (not isinstance(spec, dict) or set(spec) != fields or
                not isinstance(spec["point"], dict) or set(spec["point"]) != {"x", "y", "z"} or
                any(not _finite_number(v) or not 0 <= v <= 1 for v in spec["point"].values()) or
                not _finite_number(spec["scale"]) or spec["scale"] <= 0):
            raise CaseConfigError(f"response.{key} requires a normalized 3D point and positive scale")
        if key == "projection":
            direction = spec["direction"]
            if (not isinstance(direction, list) or len(direction) != 3 or
                    any(not _finite_number(v) for v in direction) or
                    not math.isfinite(math.hypot(*direction)) or math.hypot(*direction) == 0):
                raise CaseConfigError("response.projection requires a finite nonzero 3D direction")
        other = "projection" if key == "magnitude" else "magnitude"
        if response[other] is not None:
            raise CaseConfigError(f"response.{other} is incompatible with {response['type']}")
    elif response["type"] in ("displacement_projection", "displacement_magnitude"):
        if not (resolved["dimension"] == 2 and resolved["benchmark"] == "cantilever" and
                resolved["mesh"]["type"] == "generated_rectangle" and
                resolved["formulation"] == "NAND" and resolved["optimizer"] == "MMA" and
                resolved["optimization"]["design_filter"] == "two_field_density" and
                resolved["run_mode"] == "optimization" and not resolved["constraints"] and
                not resolved["load"]["cases"] and not resolved["domain_regions"] and
                resolved["optimization"]["projection_mode"] == "single" and
                resolved["optimization"]["regularization_type"] == "none" and
                resolved["optimization"]["design_filter"] != "sensitivity"):
            raise CaseConfigError(
                "displacement projection objective requires single-load generated 2D "
                "NAND MMA cantilever with density filtering and no other constraints"
            )
        if response["type"] == "displacement_magnitude":
            magnitude = response["magnitude"]
            if not isinstance(magnitude, dict) or set(magnitude) != {"point", "scale"}:
                raise CaseConfigError("response.magnitude must contain point and scale")
            point, scale = magnitude["point"], magnitude["scale"]
            if (not isinstance(point, dict) or set(point) != {"x", "y"} or
                    any(not _finite_number(v) or not 0 <= v <= 1 for v in point.values()) or
                    not _finite_number(scale) or scale <= 0):
                raise CaseConfigError("response.magnitude requires a normalized point and positive scale")
            if response["projection"] is not None:
                raise CaseConfigError("response.projection requires displacement_projection")
        else:
            projection = response["projection"]
            if not isinstance(projection, dict) or set(projection) != {"point", "direction", "scale"}:
                raise CaseConfigError("response.projection must contain point, direction and scale")
            point, direction, scale = (projection[k] for k in ("point", "direction", "scale"))
            if (not isinstance(point, dict) or set(point) != {"x", "y"} or
                    any(not _finite_number(v) or not 0 <= v <= 1 for v in point.values()) or
                    not isinstance(direction, list) or len(direction) != 2 or
                    any(not _finite_number(v) for v in direction) or
                    not math.isfinite(math.hypot(*direction)) or math.hypot(*direction) == 0 or
                    not _finite_number(scale) or scale <= 0):
                raise CaseConfigError("response.projection requires a normalized point, nonzero direction and positive scale")
    elif response["projection"] is not None:
        raise CaseConfigError("response.projection requires displacement_projection")
    if response["type"] != "displacement_magnitude" and response["magnitude"] is not None:
        raise CaseConfigError("response.magnitude requires displacement_magnitude")
    if (resolved["benchmark"] == "uniform_square_center_sink" and
            response["type"] != "thermal_compliance"):
        raise CaseConfigError(
            "uniform_square_center_sink requires thermal_compliance response"
        )
    region = response["region"]
    if response["type"] in ("mean_temperature", "ks_maximum_temperature"):
        if not isinstance(region["name"], str) or not region["name"].strip():
            raise CaseConfigError("response.region.name is required for mean_temperature")
        region_keys = ["x_min", "x_max", "y_min", "y_max"]
        if resolved["dimension"] == 3:
            region_keys.extend(["z_min", "z_max"])
        elif "response" in case and "region" in case["response"] and any(
            key in case["response"]["region"] for key in ("z_min", "z_max")
        ):
            raise CaseConfigError("response.region z bounds require dimension 3")
        for key in region_keys:
            if not _finite_number(region[key]):
                raise CaseConfigError(f"response.region.{key} must be finite")
        valid_bounds = (
            0.0 <= region["x_min"] < region["x_max"] <= 1.0
            and 0.0 <= region["y_min"] < region["y_max"] <= 1.0
        )
        if resolved["dimension"] == 3:
            valid_bounds = valid_bounds and (
                0.0 <= region["z_min"] < region["z_max"] <= 1.0
            )
        if not valid_bounds:
            raise CaseConfigError("response.region bounds must be ordered inside the domain")

    constraints = resolved["constraints"]
    if constraints:
        if resolved["physics"] == "heat" and len(constraints) > 1:
            raise CaseConfigError("heat currently supports one response inequality alongside volume")
        if resolved["optimizer"] == "GCMMA":
            raise CaseConfigError(
                "GCMMA currently supports only the volume inequality; response constraints are unsupported"
            )
        displacement_requested = any(
            isinstance(item, dict) and
            item.get("type") in ("displacement_projection", "displacement_magnitude")
            for item in constraints
        )
        ks_stress_requested = any(
            isinstance(item, dict) and
            item.get("type") in ("ks_maximum_von_mises_stress",
                                 "ks_maximum_principal_stress",
                                 "ks_minimum_principal_stress")
            for item in constraints
        )
        paired_von_mises = (
            len(constraints) == 2 and all(
                isinstance(item, dict) and item.get("type") == "ks_maximum_von_mises_stress"
                for item in constraints
            ) and resolved["physics"] == "elasticity" and resolved["dimension"] == 2 and
            resolved["benchmark"] == "cantilever" and
            resolved["mesh"]["type"] == "generated_rectangle" and
            resolved["formulation"] == "NAND" and resolved["optimizer"] == "MMA"
        )
        if any(isinstance(item, dict) and item.get("type") in
               ("ks_maximum_principal_stress", "ks_minimum_principal_stress")
               for item in constraints) and not (
                resolved["physics"] == "elasticity" and resolved["benchmark"] == "l_bracket"
                and resolved["mesh"]["type"] == "gmsh"
                and resolved["discretization"]["kinematics"] == "plane_stress"):
            raise CaseConfigError("principal stress currently requires a plane-stress Gmsh L-bracket")
        if displacement_requested and ks_stress_requested and not (
                resolved["physics"] == "elasticity" and resolved["dimension"] == 2 and
                resolved["benchmark"] in ("cantilever", "l_bracket") and
                resolved["formulation"] == "NAND" and resolved["optimizer"] == "MMA" and
                len(constraints) == 2 and
                {item.get("type") for item in constraints if isinstance(item, dict)} in (
                    {"displacement_projection", "ks_maximum_von_mises_stress"},
                    {"displacement_magnitude", "ks_maximum_von_mises_stress"})):
            raise CaseConfigError(
                "combined elasticity constraints require one displacement and one stress bound "
                "on a 2D NAND MMA cantilever or Gmsh L-bracket"
            )
        if (constraints and resolved["physics"] == "elasticity" and
                not displacement_requested and not ks_stress_requested):
            raise CaseConfigError(
                "elasticity constraints currently support only displacement_projection, displacement_magnitude or ks_maximum_von_mises_stress"
            )
        if displacement_requested and not (
                resolved["physics"] == "elasticity" and
                resolved["dimension"] == 2 and
                resolved["benchmark"] in ("cantilever", "l_bracket") and
                resolved["formulation"] == "NAND" and
                resolved["optimizer"] == "MMA" and
                resolved["run_mode"] == "optimization"):
            raise CaseConfigError(
                "displacement_projection requires a 2D NAND elasticity "
                "cantilever optimization with optimizer=MMA"
            )
        sand_constraint_case = (
            resolved["physics"] == "heat" and
            resolved["formulation"] == "SAND" and
            resolved["optimizer"] == "SAND_SQP"
        )
        mma_constraint_case = (
            resolved["physics"] == "heat" and
            resolved["formulation"] == "NAND" and
            resolved["optimizer"] == "MMA"
        )
        elasticity_displacement_case = (
            resolved["physics"] == "elasticity" and
            resolved["dimension"] == 2 and
            resolved["benchmark"] in ("cantilever", "l_bracket") and
            resolved["formulation"] == "NAND" and
            resolved["optimizer"] == "MMA" and
            resolved["run_mode"] == "optimization"
        )
        elasticity_ks_stress_case = (
            resolved["physics"] == "elasticity" and
            resolved["dimension"] == 2 and
            (resolved["benchmark"] == "cantilever" or
             (resolved["benchmark"] == "l_bracket" and
              resolved["mesh"]["type"] == "gmsh" and
              resolved["discretization"]["kinematics"] == "plane_stress" and
              resolved["formulation"] == "NAND")) and
            ((resolved["formulation"] == "NAND" and
              resolved["optimizer"] == "MMA") or
             (resolved["formulation"] == "SAND" and
              resolved["optimizer"] == "SAND_SQP")) and
            resolved["run_mode"] == "optimization"
        )
        if not (sand_constraint_case or mma_constraint_case or
                (displacement_requested and elasticity_displacement_case) or
                (ks_stress_requested and elasticity_ks_stress_case)):
            raise CaseConfigError(
                "response constraints currently require heat MMA/NAND, the "
                "bounded heat SAND/SAND_SQP case, or 2D elasticity cantilever "
                "MMA/NAND or SAND_SQP/SAND elasticity with the supported response constraint"
            )
        if displacement_requested and elasticity_displacement_case:
            if len(constraints) != 1 and not ks_stress_requested:
                raise CaseConfigError(
                    "2D elasticity displacement constraints support exactly one inequality"
                )
            if resolved["optimization"]["design_filter"] != "two_field_density":
                raise CaseConfigError(
                    "displacement_projection currently requires the density-weighted two_field_density filter"
                )
            if resolved["domain_regions"]:
                raise CaseConfigError(
                    "2D elasticity displacement constraints do not support domain_regions"
                )
            if response["type"] != "compliance":
                raise CaseConfigError(
                    "displacement_projection constraints require a compliance objective"
                )
        if ks_stress_requested:
            if not elasticity_ks_stress_case or (
                    len(constraints) != 1 and not displacement_requested and not paired_von_mises):
                raise CaseConfigError(
                    "ks_maximum_von_mises_stress currently supports one 2D elasticity response constraint alongside volume"
                )
            expected_filter = (
                {"identity", "two_field_density"}
                if resolved["formulation"] == "SAND"
                else {"two_field_density"}
            )
            gmsh_stress = (resolved["benchmark"] == "l_bracket" and
                           resolved["mesh"]["type"] == "gmsh")
            if (not gmsh_stress and
                    (resolved["mesh"]["type"] != "generated_rectangle" or
                    resolved["discretization"]["kinematics"] != "plane_strain" or
                    resolved["operator_representation"] != "assembled" or
                    resolved["optimization"]["design_filter"] not in
                      expected_filter or
                    resolved["optimization"]["regularization_type"] != "none" or
                    resolved["domain_regions"])):
                raise CaseConfigError(
                    "ks_maximum_von_mises_stress requires generated 2D plane-strain assembled elasticity, NAND two_field_density or SAND density mapping, no regularization, and no domain_regions"
                )
            if response["type"] != "compliance":
                raise CaseConfigError(
                    "ks_maximum_von_mises_stress requires the compliance objective"
                )
        if not (elasticity_displacement_case or ks_stress_requested) and \
                response["type"] != "thermal_compliance":
            raise CaseConfigError(
                "mean_temperature constraints currently require a thermal_compliance objective"
            )
        if resolved["load"]["cases"] and not (
                resolved["physics"] == "elasticity" and resolved["dimension"] == 2 and
                ((resolved["benchmark"] == "cantilever" and
                  resolved["mesh"]["type"] == "generated_rectangle") or
                 (resolved["benchmark"] == "l_bracket" and resolved["mesh"]["type"] == "gmsh")) and
                resolved["formulation"] == "NAND" and resolved["optimizer"] == "MMA" and
                not resolved["domain_regions"]):
            raise CaseConfigError(
                "response constraints with load.cases require a supported 2D NAND "
                "elasticity MMA cantilever or Gmsh L-bracket without domain regions"
            )
    for index, constraint in enumerate(constraints):
        label = f"constraints[{index}]"
        if not isinstance(constraint, dict):
            raise CaseConfigError(f"{label} must be an object")
        constraint_type = constraint.get("type")
        if not isinstance(constraint_type, str):
            raise CaseConfigError(f"{label}.type must be a string")
        if (ks_stress_requested and not displacement_requested and
                constraint_type not in ("ks_maximum_von_mises_stress",
                    "ks_maximum_principal_stress", "ks_minimum_principal_stress")):
            raise CaseConfigError(
                "KS maximum stress currently supports a single stress constraint"
            )
        if constraint_type == "displacement_projection":
            expected_fields = {
                "type", "upper_bound", "scale", "point", "direction"
            }
        elif constraint_type == "displacement_magnitude":
            expected_fields = {"type", "upper_bound", "scale", "point"}
        elif constraint_type in ("ks_maximum_von_mises_stress",
                                 "ks_maximum_principal_stress",
                                 "ks_minimum_principal_stress"):
            expected_fields = {
                "type", ("lower_bound" if constraint_type == "ks_minimum_principal_stress"
                         else "upper_bound"), "scale", "ks_parameter"
            }
            if "region" in constraint or "sampling" in constraint:
                if (constraint_type != "ks_maximum_von_mises_stress" or
                        resolved["dimension"] != 2 or resolved["formulation"] != "NAND" or
                        resolved["mesh"]["type"] != "generated_rectangle" or
                        resolved["benchmark"] != "cantilever" or resolved["optimizer"] != "MMA" or
                        resolved["operator_representation"] != "assembled"):
                    raise CaseConfigError(f"{label} custom stress sampling requires a generated "
                                          "assembled 2D NAND MMA cantilever")
                if "sampling" in constraint:
                    expected_fields.add("sampling")
                    if constraint["sampling"] not in ("cell_centers", "state_solver_quadrature_points"):
                        raise CaseConfigError(f"{label}.sampling must be cell_centers or "
                                              "state_solver_quadrature_points")
                if "region" in constraint:
                    expected_fields.add("region")
                    box = constraint["region"]
                    if (not isinstance(box, list) or len(box) != 4 or
                            not all(_finite_number(t) for t in box) or
                            not 0 <= box[0] < box[1] <= 1 or not 0 <= box[2] < box[3] <= 1):
                        raise CaseConfigError(f"{label}.region requires ordered normalized "
                                              "[x_min, x_max, y_min, y_max]")
            if "aggregation" in constraint:
                if not gmsh_stress or constraint["aggregation"] not in (
                        "conservative_maximum", "volume_normalized_log_mean_exp"):
                    raise CaseConfigError(
                        f"{label}.aggregation requires a supported aggregation for a Gmsh L-bracket"
                    )
                expected_fields.add("aggregation")
            if "feasible_line_search" in constraint:
                if (not gmsh_stress or type(constraint["feasible_line_search"]) is not bool):
                    raise CaseConfigError(
                        f"{label}.feasible_line_search requires a Gmsh L-bracket and a boolean"
                    )
                expected_fields.add("feasible_line_search")
        elif constraint_type == "ks_maximum_temperature":
            expected_fields = {
                "type", "upper_bound", "scale", "region", "ks_parameter"
            }
        else:
            expected_fields = {"type", "upper_bound", "scale", "region"}
        if resolved["physics"] == "elasticity" and resolved["load"]["cases"]:
            if "load_case" in constraint:
                name = constraint["load_case"]
                if (not isinstance(name, str) or "load_aggregation" in constraint or
                        not any(isinstance(load, dict) and load.get("name") == name
                                for load in resolved["load"]["cases"])):
                    raise CaseConfigError(f"{label}.load_case requires one declared name "
                                          "and cannot be combined with load_aggregation")
                expected_fields.add("load_case")
            elif "load_aggregation" in constraint:
                if constraint["load_aggregation"] not in ("weighted_sum", "worst_case"):
                    raise CaseConfigError(f"{label}.load_aggregation requires weighted_sum or worst_case")
                expected_fields.add("load_aggregation")
            else:
                raise CaseConfigError(f"{label} needs an explicit load_case or load_aggregation "
                                      "when multiple load cases are defined")
        if set(constraint) != expected_fields:
            raise CaseConfigError(
                f"{label} must contain exactly " + ", ".join(sorted(expected_fields))
            )
        if constraint["type"] not in capabilities["constraint_kinds"]:
            raise CaseConfigError(
                f"optimizer {resolved['optimizer']} does not declare support for "
                f"constraint kind {constraint['type']}"
            )
        bound_key = "lower_bound" if constraint_type == "ks_minimum_principal_stress" else "upper_bound"
        if not _finite_number(constraint[bound_key]):
            raise CaseConfigError(f"{label}.{bound_key} must be finite")
        if not _finite_number(constraint["scale"]) or constraint["scale"] <= 0:
            raise CaseConfigError(f"{label}.scale must be positive and finite")
        if constraint["type"] in {"displacement_projection", "displacement_magnitude"}:
            if not elasticity_displacement_case:
                raise CaseConfigError(
                    "displacement_projection requires a 2D NAND elasticity "
                    "cantilever with optimizer=MMA"
                )
            point = constraint["point"]
            if not isinstance(point, dict) or set(point) != {"x", "y"}:
                raise CaseConfigError(
                    f"{label}.point must contain exactly normalized x and y coordinates"
                )
            for axis in ("x", "y"):
                if (not _finite_number(point[axis]) or
                        not 0.0 <= point[axis] <= 1.0):
                    raise CaseConfigError(
                        f"{label}.point.{axis} must be finite and in [0, 1]"
                    )
            if constraint["type"] == "displacement_magnitude":
                if constraint["upper_bound"] < 0:
                    raise CaseConfigError(f"{label}.upper_bound must be nonnegative")
                continue
            direction = constraint["direction"]
            if (not isinstance(direction, list) or len(direction) != 2 or
                    not all(_finite_number(value) for value in direction)):
                raise CaseConfigError(
                    f"{label}.direction must contain two finite components"
                )
            direction_norm = math.hypot(direction[0], direction[1])
            if not math.isfinite(direction_norm) or direction_norm == 0.0:
                raise CaseConfigError(
                    f"{label}.direction must be nonzero and have a finite norm"
                )
            constraint["direction"] = [
                direction[0] / direction_norm,
                direction[1] / direction_norm,
            ]
            continue
        if constraint["type"] in ("ks_maximum_von_mises_stress",
                                  "ks_maximum_principal_stress", "ks_minimum_principal_stress"):
            if (constraint_type == "ks_maximum_von_mises_stress" and
                    resolved["benchmark"] == "l_bracket" and
                    constraint["upper_bound"] <= 0):
                raise CaseConfigError(f"{label}.upper_bound must be positive")
            if not ks_stress_requested or not _finite_number(
                    constraint["ks_parameter"]) or constraint["ks_parameter"] <= 0:
                raise CaseConfigError(
                    f"{label}.ks_parameter must be positive and finite"
                )
            continue
        if constraint["type"] not in {
                "mean_temperature", "ks_maximum_temperature"}:
            raise CaseConfigError(
                f"{label}.type must be mean_temperature, ks_maximum_temperature, or displacement_projection"
            )
        if constraint["type"] == "ks_maximum_temperature":
            if (resolved["physics"] != "heat" or
                    resolved["optimizer"] != "MMA" or
                    resolved["formulation"] != "NAND"):
                raise CaseConfigError(
                    "ks_maximum_temperature currently requires heat MMA/NAND"
                )
            if (not _finite_number(constraint["ks_parameter"]) or
                    constraint["ks_parameter"] <= 0.0):
                raise CaseConfigError(
                    f"{label}.ks_parameter must be positive and finite"
                )
        region = constraint["region"]
        expected_region_keys = {"name", "x_min", "x_max", "y_min", "y_max"}
        if resolved["dimension"] == 3:
            expected_region_keys |= {"z_min", "z_max"}
        if (not isinstance(region, dict) or
                set(region) != expected_region_keys):
            raise CaseConfigError(
                f"{label}.region must contain exactly "
                + ", ".join(sorted(expected_region_keys))
            )
        if not isinstance(region["name"], str) or not region["name"].strip():
            raise CaseConfigError(f"{label}.region.name must be non-empty")
        region_axes = ["x", "y"] + (
            ["z"] if resolved["dimension"] == 3 else []
        )
        for axis in region_axes:
            lower = region[f"{axis}_min"]
            upper = region[f"{axis}_max"]
            if (not _finite_number(lower) or not _finite_number(upper) or
                    not 0.0 <= lower < upper <= 1.0):
                raise CaseConfigError(
                    f"{label}.region {axis} bounds must be ordered inside [0, 1]"
                )
    if len(constraints) + 1 > capabilities["maximum_inequality_constraints"]:
        raise CaseConfigError(
            f"optimizer {resolved['optimizer']} supports at most "
            f"{capabilities['maximum_inequality_constraints']} inequality "
            "constraint(s), including the volume bound"
        )

    mesh = resolved["mesh"]
    dimension = resolved["dimension"]
    if not isinstance(mesh["physical_boundary_fluxes"], dict):
        raise CaseConfigError(
            "mesh.physical_boundary_fluxes must be an object"
        )
    gmsh_mesh_info = None
    gmsh_l_bracket = (
        resolved["physics"] == "elasticity" and
        resolved["benchmark"] == "l_bracket"
    )
    if gmsh_l_bracket and mesh["type"] != "gmsh":
        raise CaseConfigError(
            "l_bracket currently requires mesh.type=gmsh"
        )
    if (mesh["type"] != "gmsh" and
            (mesh["clamp_group"] or mesh["load_group"])):
        raise CaseConfigError(
            "mesh.clamp_group and mesh.load_group require mesh.type=gmsh"
        )
    if (mesh["type"] != "gmsh" and
            mesh["physical_boundary_fluxes"]):
        raise CaseConfigError(
            "mesh.physical_boundary_fluxes require mesh.type=gmsh"
        )
    if mesh["type"] == "gmsh":
        if (type(mesh["refinement_level"]) is not int or
                not 0 <= mesh["refinement_level"] <= 6):
            raise CaseConfigError(
                "mesh.refinement_level must be an integer from 0 to 6"
            )
        if gmsh_l_bracket:
            if (dimension != 2 or resolved["formulation"] != "NAND" or
                    resolved["run_mode"] != "optimization" or
                    resolved["optimizer"] != "MMA" or
                    resolved["discretization"]["polynomial_degree"] != 1 or
                    resolved["discretization"]["kinematics"] not in
                      {"plane_stress", "plane_strain"} or
                    resolved["operator_representation"] not in {"assembled", "matrix_free", "matrix_free_portable"} or
                    (resolved["operator_representation"] != "assembled" and
                     resolved["linear_solver"] not in {"CG", "CGJacobi"}) or
                    resolved["optimization"]["design_filter"] !=
                      "two_field_density" or
                    resolved["optimization"]["filter_storage"] != "csr" or
                    resolved["optimization"]["material_interpolation"] !=
                      "SIMP" or
                    resolved["optimization"]["penalty_final"] !=
                      resolved["optimization"]["penalty"] or
                    resolved["optimization"]["penalty_continuation_iterations"] != 0 or
                    resolved["optimization"]["regularization_type"] != "none" or
                    (resolved["response"]["type"] != "compliance" and not bracket_stress_objective) or
                    (resolved["constraints"] and not
                     (len(resolved["constraints"]) == 1 and
                      resolved["constraints"][0]["type"] in
                      ("ks_maximum_von_mises_stress", "ks_maximum_principal_stress",
                       "ks_minimum_principal_stress")) and not
                     (resolved["load"]["cases"] and len(resolved["constraints"]) == 2 and
                      {c.get("type") for c in resolved["constraints"]} in
                      ({"ks_maximum_von_mises_stress", "displacement_projection"},
                       {"ks_maximum_von_mises_stress", "displacement_magnitude"}))) or
                    (resolved["load"]["cases"] and not resolved["constraints"])):
                raise CaseConfigError(
                    "Gmsh l_bracket currently requires 2D Q1 plane elasticity, "
                    "NAND, MMA, SIMP, assembled or portable CG operators, two_field_density, "
                    "and one stress constraint or two named loads with separate stress/displacement constraints"
                )
            if mesh["refinement_level"] != 0:
                raise CaseConfigError(
                    "Gmsh l_bracket currently does not support mesh refinement"
                )
        elif (dimension != 2 or resolved["physics"] != "heat" or
              resolved["benchmark"] != "volume_to_sink" or
              resolved["formulation"] != "NAND" or
              resolved["run_mode"] != "optimization" or
              resolved["optimizer"] not in {"OC", "MMA"} or
              resolved["discretization"]["polynomial_degree"] != 1 or
              resolved["operator_representation"] not in
                {"assembled", "matrix_free_portable"}):
            raise CaseConfigError(
                "Gmsh optimization currently supports 2D Q1 NAND heat "
                "volume_to_sink cases with OC or MMA and assembled or portable operators"
            )
        mesh_file = mesh["file"]
        if (not isinstance(mesh_file, str) or not mesh_file.strip() or
                Path(mesh_file).is_absolute()):
            raise CaseConfigError("mesh.file must be a case-relative Gmsh path")
        try:
            mesh_path = (case_path.parent / mesh_file).resolve()
            if gmsh_l_bracket:
                gmsh_mesh_info = inspect_structured_active_quad_grid(mesh_path)
            elif resolved["physics"] == "heat":
                # Heat imports use a structured role map over the bounding grid;
                # absent cells are explicit void locations in that map.
                gmsh_mesh_info = inspect_structured_quad_grid(
                    mesh_path, allow_missing_cells=True,
                    include_boundary_cells=True)
            else:
                gmsh_mesh_info = inspect_structured_quad_grid(mesh_path)
        except (GmshMeshError, OSError) as error:
            label = ("active structured Gmsh L-bracket" if gmsh_l_bracket
                     else "structured Gmsh heat")
            raise CaseConfigError(f"invalid {label} mesh: {error}") from error
        for field, measured in (("nx", gmsh_mesh_info["nx"]),
                                ("ny", gmsh_mesh_info["ny"])):
            if field in case.get("mesh", {}) and case["mesh"][field] != measured:
                raise CaseConfigError(
                    f"mesh.{field} must match the Gmsh file ({measured})"
                )
        for field, measured in (("width", gmsh_mesh_info["extent_xy"][0]),
                                ("height", gmsh_mesh_info["extent_xy"][1])):
            if (field in case.get("mesh", {}) and
                    (not _finite_number(mesh[field]) or
                     not math.isclose(mesh[field], measured,
                                      rel_tol=1e-12, abs_tol=1e-12))):
                raise CaseConfigError(
                    f"mesh.{field} must match the Gmsh file ({measured:g})"
                )
        if "origin" in case.get("mesh", {}):
            supplied_origin = mesh["origin"]
            if (not isinstance(supplied_origin, list) or
                    len(supplied_origin) != 2 or
                    not all(_finite_number(value) for value in supplied_origin) or
                    any(not math.isclose(actual, expected, rel_tol=1e-12,
                                         abs_tol=1e-12)
                        for actual, expected in zip(
                            supplied_origin, gmsh_mesh_info["origin_xy"]))):
                raise CaseConfigError("mesh.origin must match the Gmsh file")
        mesh["nx"], mesh["ny"] = gmsh_mesh_info["nx"], gmsh_mesh_info["ny"]
        mesh["active_cell_count"] = gmsh_mesh_info["active_cell_count"]
        mesh["active_domain_measure"] = gmsh_mesh_info["active_domain_measure"]
        mesh["origin"] = list(gmsh_mesh_info["origin_xy"])
        mesh["width"], mesh["height"] = gmsh_mesh_info["extent_xy"]
        mesh["gmsh_boundary_groups"] = gmsh_mesh_info["boundary_groups"]
        cell_group_counts = {}
        for row in gmsh_mesh_info["cells_yx"]:
            for group_name in row:
                if group_name is None:
                    continue
                cell_group_counts[group_name] = (
                    cell_group_counts.get(group_name, 0) + 1
                )
        mesh["gmsh_domain_groups"] = [
            {"name": name, "element_count": count}
            for name, count in sorted(cell_group_counts.items())
        ]
        mesh["cell_spacing"] = [
            spacing / (1 << mesh["refinement_level"])
            for spacing in gmsh_mesh_info["spacing_xy"]
        ]
        known_boundary_groups = {
            group["name"]: group["tag"]
            for group in gmsh_mesh_info["boundary_groups"]
        }
        if gmsh_l_bracket:
            clamp_group = mesh["clamp_group"]
            load_group = mesh["load_group"]
            if (not isinstance(clamp_group, str) or not clamp_group.strip() or
                    not isinstance(load_group, str) or not load_group.strip()):
                raise CaseConfigError(
                    "Gmsh l_bracket requires mesh.clamp_group and mesh.load_group names"
                )
            if clamp_group == load_group:
                raise CaseConfigError(
                    "mesh.clamp_group and mesh.load_group must name distinct groups"
                )
            missing_groups = {clamp_group, load_group} - set(known_boundary_groups)
            if missing_groups:
                raise CaseConfigError(
                    "Gmsh l_bracket boundary group(s) not found: " +
                    ", ".join(sorted(missing_groups))
                )
            # Fix the benchmark geometry: a removed upper-right 60% square
            # leaves 40% width arms on a unit square outer envelope.
            nx, ny = gmsh_mesh_info["nx"], gmsh_mesh_info["ny"]
            notch_x, notch_y = round(0.4 * nx), round(0.4 * ny)
            if (notch_x <= 0 or notch_y <= 0 or
                    abs(notch_x / nx - 0.4) > 1e-12 or
                    abs(notch_y / ny - 0.4) > 1e-12):
                raise CaseConfigError(
                    "Gmsh l_bracket requires grid-aligned 40% leg widths"
                )
            cells = gmsh_mesh_info["cells_yx"]
            for y, row in enumerate(cells):
                for x, group_name in enumerate(row):
                    should_be_active = not (x >= notch_x and y >= notch_y)
                    if (group_name is not None) != should_be_active:
                        raise CaseConfigError(
                            "Gmsh l_bracket cells must omit exactly the upper-right 60% by 60% notch"
                        )
            if not math.isclose(gmsh_mesh_info["extent_xy"][0], 1.0,
                                rel_tol=1e-12, abs_tol=1e-12) or not math.isclose(
                    gmsh_mesh_info["extent_xy"][1], 1.0,
                    rel_tol=1e-12, abs_tol=1e-12):
                raise CaseConfigError(
                    "Gmsh l_bracket requires a 1 by 1 unit-square outer envelope"
                )
            if (not math.isclose(gmsh_mesh_info["origin_xy"][0], 0.0,
                                 abs_tol=1e-12) or not math.isclose(
                    gmsh_mesh_info["origin_xy"][1], 0.0, abs_tol=1e-12)):
                raise CaseConfigError("Gmsh l_bracket origin must be [0, 0]")
            mesh["gmsh_clamp_boundary_id"] = known_boundary_groups[clamp_group]
            mesh["gmsh_load_boundary_id"] = known_boundary_groups[load_group]
            mesh["active_cell_count"] = gmsh_mesh_info["active_cell_count"]
            mesh["active_domain_measure"] = gmsh_mesh_info["active_domain_measure"]
            mesh["active_cells_xy"] = [
                [x, y]
                for y, row in enumerate(gmsh_mesh_info["cells_yx"])
                for x, group_name in enumerate(row) if group_name is not None
            ]
            mesh["bounding_grid_subdivisions"] = [nx, ny]
            # Imported optimization fields are indexed by deal.II's active
            # cell index, which is also the order written by the optimizer.
            mesh["active_cell_order"] = "deal.II active_cell_index"
            if not isinstance(mesh["physical_boundary_ids"], dict):
                raise CaseConfigError(
                    "mesh.physical_boundary_ids must be an object"
                )
            if mesh["physical_boundary_ids"]:
                raise CaseConfigError(
                    "mesh.physical_boundary_ids is only used by Gmsh heat cases"
                )
            if mesh["physical_boundary_fluxes"]:
                raise CaseConfigError(
                    "mesh.physical_boundary_fluxes is only used by Gmsh heat cases"
                )
            if resolved["load"]["source_regions"] or resolved["load"]["sampled_source"]:
                raise CaseConfigError("Gmsh l_bracket does not support heat sources")
        else:
            if mesh["clamp_group"] or mesh["load_group"]:
                raise CaseConfigError(
                    "mesh.clamp_group and mesh.load_group are supported only for Gmsh l_bracket"
                )
            boundary_ids = mesh["physical_boundary_ids"]
            if not isinstance(boundary_ids, dict):
                raise CaseConfigError("mesh.physical_boundary_ids must be an object")
            if set(boundary_ids) != set(known_boundary_groups):
                raise CaseConfigError(
                    "mesh.physical_boundary_ids must map every Gmsh boundary group exactly once"
                )
            if any(type(value) is not int or value < 0 or value > 4
                   for value in boundary_ids.values()):
                raise CaseConfigError(
                    "Gmsh heat boundary IDs must be canonical side IDs 0..3 or sink ID 4"
                )
            if 4 not in boundary_ids.values():
                raise CaseConfigError(
                    "mesh.physical_boundary_ids must map a named sink group to solver ID 4"
                )
            mesh["gmsh_boundary_remapping"] = [
                [known_boundary_groups[name], boundary_ids[name]]
                for name in sorted(boundary_ids)
            ]
            physical_fluxes = mesh["physical_boundary_fluxes"]
            if set(physical_fluxes) - set(known_boundary_groups):
                raise CaseConfigError(
                    "mesh.physical_boundary_fluxes keys must name Gmsh boundary groups"
                )
            fluxes_by_solver_id = {}
            for name, value in physical_fluxes.items():
                if not _finite_number(value) or value == 0.0:
                    raise CaseConfigError(
                        "Gmsh boundary heat fluxes must be finite and nonzero"
                    )
                solver_id = boundary_ids[name]
                if solver_id == 4:
                    raise CaseConfigError(
                        "the Gmsh sink group cannot also prescribe a heat flux"
                    )
                fluxes_by_solver_id.setdefault(solver_id, []).append((name, value))
            for solver_id, selected in fluxes_by_solver_id.items():
                mapped_groups = [name for name, value in boundary_ids.items()
                                 if value == solver_id]
                if (set(name for name, _ in selected) != set(mapped_groups) or
                        len({value for _, value in selected}) != 1):
                    raise CaseConfigError(
                        "all Gmsh groups sharing a canonical boundary ID must prescribe the same heat-flux condition"
                    )
            mesh["gmsh_boundary_fluxes"] = [
                [solver_id, selected[0][1]]
                for solver_id, selected in sorted(fluxes_by_solver_id.items())
            ]
            boundary_measures = {
                group["name"]: group["measure"]
                for group in gmsh_mesh_info["boundary_groups"]
            }
            mesh["gmsh_boundary_flux_integral"] = sum(
                flux * boundary_measures[name]
                for name, flux in physical_fluxes.items()
            )
            if resolved["load"]["source_regions"] or resolved["load"]["sampled_source"]:
                raise CaseConfigError(
                    "Gmsh heat optimization currently requires a uniform heat source"
                )
            if resolved["load"]["cases"]:
                raise CaseConfigError(
                    "Gmsh heat optimization currently supports one source and no multiple load cases"
                )
    if dimension == 3:
        if "nz" not in case.get("mesh", {}):
            raise CaseConfigError("mesh.nz is required for a 3D generated_box")
        if "depth" not in case.get("mesh", {}):
            raise CaseConfigError("mesh.depth is required for a 3D generated_box")
        if mesh["type"] != "generated_box":
            raise CaseConfigError("mesh.type must be generated_box for dimension 3")
    elif mesh["type"] not in {"generated_rectangle", "gmsh"}:
        raise CaseConfigError("mesh.type must be generated_rectangle for dimension 2")
    for key in (("nx", "ny", "nz") if dimension == 3 else ("nx", "ny")):
        if type(mesh[key]) is not int or mesh[key] <= 0:
            raise CaseConfigError(f"mesh.{key} must be a positive integer")
    if (type(mesh["refinement_level"]) is not int or
            mesh["refinement_level"] < 0 or mesh["refinement_level"] > 6):
        raise CaseConfigError("mesh.refinement_level must be an integer from 0 to 6")
    refinement_factor = 1 << mesh["refinement_level"]
    base_subdivisions = [mesh["nx"], mesh["ny"]]
    if dimension == 3:
        base_subdivisions.append(mesh["nz"])
    effective_subdivisions = [value * refinement_factor
                              for value in base_subdivisions]
    effective_cell_count = math.prod(effective_subdivisions)
    if gmsh_l_bracket:
        effective_cell_count = mesh["active_cell_count"]
    sand_cell_limit = capabilities.get(
        "maximum_design_cells_by_physics", {}
    ).get(resolved["physics"], capabilities["maximum_design_cells"])
    if (resolved["optimizer"] == "SAND_SQP" and
            effective_cell_count > sand_cell_limit):
        raise CaseConfigError(
            f"SAND_SQP preflight is limited to "
            f"{sand_cell_limit} design cells for {resolved['physics']}; "
            f"requested mesh has {effective_cell_count}"
        )
    if resolved["optimizer"] == "SAND_SQP":
        state_dof_limit = capabilities.get(
            "maximum_state_dofs_by_physics", {}
        ).get(resolved["physics"])
        if state_dof_limit is not None and resolved["physics"] == "elasticity":
            nx, ny = effective_subdivisions
            q1_state_dofs = 2 * (nx + 1) * (ny + 1)
            if q1_state_dofs > state_dof_limit:
                raise CaseConfigError(
                    f"elasticity SAND_SQP preflight is limited to "
                    f"{state_dof_limit} state DoFs; requested mesh has "
                    f"{q1_state_dofs}"
                )
            load_case_count = max(1, len(resolved["load"]["cases"]))
            packed_variables = effective_cell_count + load_case_count * q1_state_dofs
            system_dimension_limit = capabilities.get(
                "maximum_optimizer_system_dimension_by_physics", {}
            ).get("elasticity", 768)
            system_dimension = packed_variables + load_case_count * q1_state_dofs
            if system_dimension > system_dimension_limit:
                raise CaseConfigError(
                    "elasticity SAND_SQP preflight is limited to "
                    f"{system_dimension_limit} optimizer-system dimensions; "
                    f"requested {system_dimension}"
                )
    direct_solver = not resolved["linear_solver"].startswith("CG")
    maximum_cells = (
        32768 if dimension == 2 and direct_solver else
        131072 if dimension == 2 else
        8192 if direct_solver else
        65536
    )
    if degree == 2:
        # Q2 has 9 versus 4 local scalar basis functions in 2D and 27 versus
        # 8 in 3D. Keep the direct 3D cap at its measured 1024-cell rung.
        # Only 3D Q2 matrix-free CG gets the measured 32768-cell reference
        # rung. Keep assembled iterative and direct Q2 at the conservative
        # 8192-cell and measured 1024-cell ceilings, respectively.
        divisor = (2 if (not direct_solver and
                         resolved["operator_representation"] == "matrix_free")
                   else 8) if dimension == 3 else 4
        maximum_cells = max(1, maximum_cells // divisor)
    if effective_cell_count > maximum_cells:
        raise CaseConfigError(
            f"refined mesh has {effective_cell_count} cells, above the "
            f"preflight limit of {maximum_cells} for polynomial degree {degree}, "
            "dimension, and solver; "
            "reduce mesh.refinement_level or use a supported iterative solver"
        )
    # A uniform structured h-refinement level subdivides every input cell by
    # two per axis. Keep the input grid intact and expose the actual grid used
    # by the runner so manifests and result metadata describe the solve.
    mesh["effective_subdivisions"] = effective_subdivisions
    for constraint in constraints:
        if constraint["type"] == "ks_maximum_von_mises_stress" and "region" in constraint:
            from bisect import bisect_left
            box = constraint["region"]
            for n, lo, hi in zip(effective_subdivisions, box[::2], box[1::2], strict=True):
                first = bisect_left(range(n), lo, key=lambda i: (i+.5)/n)
                if first == n or (first+.5)/n > hi:
                    raise CaseConfigError("KS stress region contains no cell centers")
    if resolved["optimizer"] in {"BESO", "BESO_CONNECTED", "ESO"}:
        nx, ny = effective_subdivisions[:2]
        if nx * ny < 100:
            raise CaseConfigError(
                "binary evolutionary optimizers require at least 100 cells for their discrete updates"
            )
        patch = resolved["load"]["patch"]
        lo = patch["center_y"] - 0.5 * patch["width_y"]
        hi = patch["center_y"] + 0.5 * patch["width_y"]
        # Match the clipped traction integration, including partial faces.
        loaded = sum(min((row + 1) / ny, hi) - max(row / ny, lo) > 1e-14
                     for row in range(ny))
        if not loaded:
            raise CaseConfigError("binary traction patch has no positive face overlap")
        target_cells = math.floor(
            resolved["optimization"]["volume_fraction"] * nx * ny + 1e-12
        )
        if (resolved["optimizer"] == "ESO" and target_cells < nx * ny and
                min(opt["move_limit"], 0.02) * nx * ny + 1e-12 < 1):
            raise CaseConfigError("ESO removal budget is smaller than one cell")
        required = ny + (loaded if nx > 1 else 0)
        if target_cells < required:
            raise CaseConfigError(
                "binary evolutionary target volume is smaller than its required clamp and load attachment cells"
            )
        # A four-neighbor path needs at least one cell per interior column,
        # regardless of how the connected design is initialized.
        if resolved["optimizer"] == "BESO_CONNECTED" and target_cells < required + max(0, nx - 2):
            raise CaseConfigError("BESO target volume is too small for a connected support path")
    axes = ("x", "y", "z")[:dimension]
    origin = mesh["origin"]
    if (not isinstance(origin, list) or len(origin) != dimension or
            not all(_finite_number(value) for value in origin)):
        raise CaseConfigError(
            f"mesh.origin must contain exactly {dimension} finite coordinates "
            f"({', '.join(axes)})"
        )
    extent_keys = ("width", "height", "depth")[:dimension]
    if (dimension == 2 and resolved["benchmark"] == "mbb_full" and
            mesh["nx"] % 2 != 0):
        raise CaseConfigError("mbb_full center load requires an even mesh.nx")
    for key in extent_keys:
        if not _finite_number(mesh[key]) or mesh[key] <= 0:
            raise CaseConfigError(f"mesh.{key} must be a positive finite number")

    variable_geometry = (
        (resolved["physics"] == "elasticity" and resolved["benchmark"] in
         {"cantilever", "mbb_half"}) or
        (resolved["physics"] == "heat" and resolved["benchmark"] in
         {"volume_to_sink", "uniform_square_center_sink"})
    )
    if (not all(math.isfinite(o + mesh[key]) and o + mesh[key] > o
                for o, key in zip(origin, extent_keys)) or
            not 0 < math.prod(mesh[key] for key in extent_keys) < math.inf):
        shape = "box" if dimension == 3 else "rectangle"
        raise CaseConfigError(f"{dimension}D mesh bounds must define a finite positive {shape}")
    if (resolved["benchmark"] == "uniform_square_center_sink" and
            not math.isclose(mesh["width"], mesh["height"], rel_tol=1e-12)):
        raise CaseConfigError("uniform_square_center_sink requires a square domain")
    if not variable_geometry:
        if resolved["physics"] == "heat":
            required_extent = (1.0, 1.0) if dimension == 2 else (1.0, 1.0, 1.0)
        elif resolved["benchmark"] in {"mbb_half", "mbb_full"}:
            required_extent = (3.0, 1.0)
        elif resolved["benchmark"] == "l_bracket":
            required_extent = (1.0, 1.0)
        else:
            required_extent = (2.0, 1.0) if dimension == 2 else (2.0, 1.0, 1.0)
        extent = tuple(mesh[key] for key in extent_keys)
        if (any(not math.isclose(actual, expected)
                for actual, expected in zip(extent, required_extent)) or
                any(not math.isclose(value, 0.0) for value in origin)):
            domain = " by ".join(f"{value:g}" for value in required_extent)
            raise CaseConfigError(
                "mesh geometry variation is not supported for "
                f"{resolved['physics']} {resolved['benchmark']} in "
                f"{dimension}D; use zero origin and the canonical "
                f"{domain} domain"
            )

    if mesh["type"] == "gmsh" and (not gmsh_l_bracket or resolved["domain_regions"]):
        resolved["domain_regions"], mesh["domain_role_codes_yx"] = (
            _resolve_gmsh_domain_regions(
                resolved["domain_regions"], gmsh_mesh_info,
                mesh["refinement_level"])
        )
    elif mesh["type"] != "gmsh":
        resolved["domain_regions"] = _resolve_domain_regions(
            resolved["domain_regions"], resolved["physics"],
            resolved["benchmark"], resolved["formulation"],
            resolved["run_mode"], dimension, mesh, resolved["optimizer"],
            resolved["optimization"]["design_filter"],
            resolved["optimization"]["regularization_type"],
            resolved["load"]["cases"],
            resolved["response"]["type"],
            resolved["constraints"],
        )
    if resolved.get("volume_constraints"):
        axes = ("x", "y", "z")[:dimension]
        lengths = [mesh[key] for key in ("width", "height", "depth")[:dimension]]
        if any(not _finite_number(value) or value <= 0 for value in lengths):
            raise CaseConfigError("volume bounds require positive finite domain dimensions")
        domain = (mesh["active_domain_measure"] if mesh["type"] == "gmsh" else
                  math.prod(lengths))
        if not math.isfinite(domain) or domain <= 0:
            raise CaseConfigError("volume bounds require a finite domain measure")
        if mesh["type"] == "gmsh" and "domain_role_codes_yx" in mesh:
            roles = mesh["domain_role_codes_yx"]
            cell_measure = math.prod(mesh["cell_spacing"])
            design = roles.count(0) * cell_measure
            fixed = roles.count(1) * cell_measure
        else:
            fixed = sum(math.prod(region["bounds"][axis][1] - region["bounds"][axis][0]
                                  for axis in axes)
                        for region in resolved["domain_regions"]
                        if region["role"] == "nondesign_solid")
            passive = sum(math.prod(region["bounds"][axis][1] - region["bounds"][axis][0]
                                    for axis in axes)
                          for region in resolved["domain_regions"]
                          if region["role"] != "design")
            design = domain - passive
        fraction = resolved["optimization"]["volume_fraction"]
        if not _finite_number(fraction) or design <= 0:
            raise CaseConfigError("volume bounds require a finite fraction and nonempty design domain")
        for bound in resolved["volume_constraints"]:
            kind, upper = bound["type"], bound["upper_bound"]
            if kind == "volume":
                converted = upper / design
            elif kind == "volume_fraction":
                converted = upper
            elif kind == "total_volume":
                converted = (upper - fixed) / design
            else:
                converted = (upper * domain - fixed) / design
            fraction = min(fraction, converted)
        resolved["optimization"]["volume_fraction"] = fraction
    table = resolved["material_table"]
    if not isinstance(table, dict):
        raise CaseConfigError("material_table must be an object")
    heat_materials = (
            resolved["physics"] == "heat" and
            resolved["benchmark"] == "volume_to_sink")
    elastic_materials = (
            resolved["physics"] == "elasticity" and
        resolved["benchmark"] in {"cantilever", "l_bracket"})
    if table and not (
            (heat_materials or elastic_materials) and dimension in {2, 3} and
            (mesh["type"] == ("generated_rectangle" if dimension == 2 else "generated_box") or
             gmsh_l_bracket or
             (heat_materials and dimension == 2 and mesh["type"] == "gmsh" and
              not resolved["realization"]["enabled"] and
              resolved["discretization"]["polynomial_degree"] == 1)) and
            resolved["formulation"] == "NAND" and
            resolved["run_mode"] == "optimization" and
            resolved["response"]["type"] == ("thermal_compliance" if heat_materials else "compliance") and
            (not resolved["constraints"] or gmsh_l_bracket) and
            (not resolved["realization"]["enabled"] or gmsh_l_bracket or (
                resolved["optimization"]["material_interpolation"] == "SIMP" and
                (dimension == 3 or (
                    resolved["discretization"]["polynomial_degree"] == 1 and
                    resolved["discretization"]["kinematics"] == "plane_strain")) and
                not resolved["load"]["cases"] and
                not resolved["load"]["source_regions"] and
                resolved["load"]["sampled_source"] is None)) and
            resolved["optimizer"] in ({"OC", "MMA", "GCMMA"} if dimension == 2 else {"OC", "MMA"})):
        raise CaseConfigError(
            "material_table requires generated NAND heat or elasticity compliance "
            "with supported regional optimizers; regional solid realization requires "
            "SIMP, Q1 plane strain in 2D, and one uniform load"
        )
    property_name = "thermal_conductivity" if heat_materials else "young_modulus"
    base_property = resolved["material"][property_name]
    if table and (not _finite_number(base_property) or base_property <= 0):
        raise CaseConfigError(f"material.{property_name} must be positive and finite")
    for name, properties in table.items():
        required_properties = ({"thermal_conductivity"} if heat_materials else
                               {"young_modulus", "poisson_ratio"})
        if (not isinstance(name, str) or name == "default" or
                re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", name) is None or
                not isinstance(properties, dict) or
                set(properties) != required_properties or
                not _finite_number(properties[property_name]) or
                properties[property_name] <= 0 or
                not 0 < properties[property_name] / base_property < math.inf):
            raise CaseConfigError(f"material_table entries require valid names and positive finite {property_name}")
        if elastic_materials:
            nu = properties["poisson_ratio"]
            if not _finite_number(nu) or not -1 < nu < 0.5:
                raise CaseConfigError("elastic material_table poisson_ratio must lie in (-1, 0.5)")
            if (nu != resolved["material"]["poisson_ratio"] and
                    not gmsh_l_bracket and
                    resolved["operator_representation"] not in ("assembled", "matrix_free_portable")):
                raise CaseConfigError(
                    "variable Poisson ratios require assembled or portable elasticity"
                )
    for region in resolved["domain_regions"]:
        if "material" in region:
            if (region["role"] == "nondesign_void" or
                    not isinstance(region["material"], str) or
                    region["material"] not in table):
                raise CaseConfigError("region material must reference a table entry on a design or solid region")
    if table and heat_materials and mesh["type"] == "gmsh":
        mesh["gmsh_material_regions"] = _gmsh_heat_material_regions(
            mesh, gmsh_mesh_info, resolved["domain_regions"])
    if gmsh_l_bracket and (table or resolved["domain_regions"]):
        groups = {group["name"]: group["tag"] for group in
                  inspect_gmsh(mesh_path)["physical_groups"]
                  if group["dimension"] == 2}
        if resolved["domain_regions"]:
            regions = resolved["domain_regions"]
            roles = mesh["domain_role_codes_yx"]
            mesh["physical_groups_yx"] = [
                [groups[group] if group is not None else None for group in row]
                for row in gmsh_mesh_info["cells_yx"]]
            mesh["gmsh_design_roles"] = [
                dict(physical_id=groups[r["physical_group"]], role=r["role"])
                for r in regions]
            for group in mesh["gmsh_boundary_groups"]:
                if group["name"] in (mesh["clamp_group"], mesh["load_group"]) and any(
                        roles[y*mesh["nx"]+x] == 2 for x, y in group["active_cells_xy"]):
                    raise CaseConfigError("keep-out cells cannot carry a clamp or load")
            assignments = {r["physical_group"]: r["material"]
                           for r in regions if "material" in r}
            if set(table) - set(assignments.values()):
                raise CaseConfigError("Gmsh region material table has unassigned entries")
        else:
            if set(table) - set(groups):
                raise CaseConfigError("Gmsh L-bracket material names must identify 2D physical groups")
            assignments = {name: name for name in table}
        mesh["gmsh_elastic_materials"] = [
            dict(physical_id=groups[group], **table[name])
            for group, name in sorted(assignments.items())]
    def validate_face_fluxes(values, label):
        faces = {"x_max", "y_min", "y_max"}
        if dimension == 3:
            faces.update({"z_min", "z_max"})
        if not (resolved["physics"] == "heat" and
                resolved["benchmark"] == "volume_to_sink" and
                mesh["type"] == ("generated_rectangle" if dimension == 2 else "generated_box") and
                resolved["formulation"] == "NAND" and
                resolved["run_mode"] == "optimization" and
                resolved["operator_representation"] == "assembled" and
                resolved["response"]["type"] == "thermal_compliance" and
                not resolved["constraints"] and
                (dimension == 2 or not resolved["realization"]["enabled"])):
            raise CaseConfigError(f"{label} requires generated assembled NAND heat compliance "
                                  "without constraints or 3D realization")
        if (not isinstance(values, dict) or set(values) - faces or
                any(not _finite_number(v) or v == 0 for v in values.values())):
            raise CaseConfigError(f"{label} must map non-sink faces {sorted(faces)} "
                                  "to finite nonzero values")

    fluxes = resolved["load"]["boundary_fluxes"]
    if fluxes:
        validate_face_fluxes(fluxes, "load.boundary_fluxes")
        if resolved["load"]["cases"]:
            raise CaseConfigError("specify boundary_fluxes on each named load")
    elif not isinstance(fluxes, dict):
        raise CaseConfigError("load.boundary_fluxes must be an object")
    body_force = resolved["load"]["sampled_body_force"]
    if body_force is not None:
        generated = (dimension in (2, 3) and
                resolved["benchmark"] == "cantilever" and
                mesh["type"] == ("generated_rectangle" if dimension == 2 else "generated_box") and
                resolved["optimizer"] in {"OC", "MMA"})
        imported = (dimension == 2 and gmsh_l_bracket and mesh["type"] == "gmsh" and
                    resolved["optimizer"] == "MMA")
        if not (resolved["physics"] == "elasticity" and (generated or imported) and
                resolved["formulation"] == "NAND" and resolved["run_mode"] == "optimization" and
                resolved["operator_representation"] == "assembled" and
                resolved["response"]["type"] == "compliance" and
                not resolved["load"]["cases"] and not resolved["constraints"] and
                not resolved["domain_regions"] and not resolved["realization"]["enabled"]):
            raise CaseConfigError(
                "sampled body force requires generated cantilever or imported 2D L-bracket "
                "assembled NAND elasticity with compatible OC/MMA and no regions, other loads, "
                "constraints or realization")
        grid = load_body_force_grid(body_force, case_path, mesh)
        traction = resolved["load"]["vertical_resultant" if imported else "vertical_traction"]
        if (traction == 0 and
                not any(component != 0 for pair in grid["values"] for component in pair)):
            raise CaseConfigError("sampled body force and traction cannot both be zero")
    if resolved["domain_regions"]:
        if (resolved["optimization"]["design_filter"] == "three_field_projected" and
                not (resolved["physics"] == "elasticity" and dimension == 2 and
                     mesh["type"] == "generated_rectangle" and
                     resolved["optimizer"] in {"OC", "MMA"})):
            raise CaseConfigError(
                "regional smooth projection requires generated 2D elasticity with OC or MMA"
            )
        if resolved["optimization"]["regularization_type"] != "none":
            raise CaseConfigError(
                "domain_regions currently require regularization_type=none"
            )

    realization = resolved["realization"]
    if type(realization["enabled"]) is not bool:
        raise CaseConfigError("realization.enabled must be a boolean")
    if (not _finite_number(realization["threshold"]) or
            not 0.0 <= realization["threshold"] <= 1.0):
        raise CaseConfigError("realization.threshold must be finite and in [0, 1]")
    if (table or (gmsh_l_bracket and resolved["domain_regions"])) and realization["enabled"]:
        if realization["threshold"] <= resolved["optimization"]["minimum_density"]:
            raise CaseConfigError(
                "regional solid realization threshold must exceed minimum_density"
            )
        if math.prod(mesh["effective_subdivisions"]) > 32768:
            raise CaseConfigError(
                "regional solid Q1 reanalysis is limited to 32768 cells"
            )
    if (not _finite_number(realization["extrusion_thickness"]) or
            realization["extrusion_thickness"] <= 0.0):
        raise CaseConfigError(
            "realization.extrusion_thickness must be positive and finite"
        )
    if (type(realization["solid_polynomial_degree"]) is not int or
            not 1 <= realization["solid_polynomial_degree"] <= 2):
        raise CaseConfigError(
            "realization.solid_polynomial_degree must be 1 or 2"
        )
    if (type(realization["solid_refinement_level"]) is not int or
            not 0 <= realization["solid_refinement_level"] <= 4):
        raise CaseConfigError(
            "realization.solid_refinement_level must be 0, 1, 2, 3, or 4"
        )
    if (realization["solid_refinement_level"] > 2 and
            realization["solid_polynomial_degree"] > 1):
        raise CaseConfigError(
            "Q2 MBB solid analysis is capped at refinement level 2 "
            "by the assembled-matrix memory limit"
        )
    if not isinstance(realization["units"], str) or not realization["units"].strip():
        raise CaseConfigError("realization.units must be a non-empty string")
    if not isinstance(realization["attachments"], list):
        raise CaseConfigError("realization.attachments must be a list")
    heat_3d_realization = (
        realization["enabled"] and resolved["physics"] == "heat" and
        dimension == 3 and resolved["benchmark"] == "volume_to_sink" and
        mesh["type"] == "generated_box"
    )
    heat_2d_realization = (
        realization["enabled"] and resolved["physics"] == "heat" and
        dimension == 2 and
        resolved["benchmark"] in {"volume_to_sink", "uniform_square_center_sink"}
        and mesh["type"] == "generated_rectangle"
    )
    mbb_2d_realization = (
        realization["enabled"] and resolved["physics"] == "elasticity" and
        dimension == 2 and
        resolved["benchmark"] in {"mbb_half", "mbb_full"} and
        mesh["type"] == "generated_rectangle"
    )
    gmsh_l_bracket_realization = realization["enabled"] and gmsh_l_bracket
    if gmsh_l_bracket_realization and realization["attachments"]:
        raise CaseConfigError(
            "Gmsh L-bracket realization derives support and load attachments "
            "from mesh.clamp_group and mesh.load_group; realization.attachments must be empty"
        )
    if mbb_2d_realization and realization["attachments"]:
        raise CaseConfigError(
            "MBB realization uses its built-in point load and support corners; "
            "realization.attachments must be empty"
        )
    if ((realization["solid_polynomial_degree"] != 1 or
         realization["solid_refinement_level"] != 0) and
            not mbb_2d_realization):
        raise CaseConfigError(
            "solid analysis order/refinement is currently selectable only for half-MBB"
        )
    if heat_3d_realization:
        attachments = realization["attachments"]
        if len(attachments) != 1 or not isinstance(attachments[0], dict):
            raise CaseConfigError(
                "3D heat realization requires one full-face sink attachment"
            )
        sink = attachments[0]
        if set(sink) != {"name", "kind", "face", "ranges"}:
            raise CaseConfigError(
                "3D heat sink attachment must contain name, kind, face, and ranges"
            )
        if (not isinstance(sink["name"], str) or not sink["name"].strip() or
                sink["kind"] != "sink" or sink["face"] != "x_min" or
                sink["ranges"] != resolved["load"]["sink_patch_3d"]["ranges"]):
            raise CaseConfigError(
                "3D heat realization sink attachment must match load.sink_patch_3d"
            )
        if not _finite_number(resolved["load"]["heat_source"]) or \
                resolved["load"]["heat_source"] <= 0.0:
            raise CaseConfigError(
                "3D heat realization requires a positive volumetric heat source"
            )
    if heat_2d_realization:
        attachments = realization["attachments"]
        configured_sinks = resolved["load"]["sinks"]
        if not configured_sinks:
            configured_sinks = [resolved["load"]["sink"]]
        if len(attachments) != len(configured_sinks):
            raise CaseConfigError(
                "2D heat realization requires one sink attachment per configured sink"
            )
        intervals = sorted(
            (sink["center_y"] - 0.5 * sink["width_y"],
             sink["center_y"] + 0.5 * sink["width_y"])
            for sink in configured_sinks
        )
        for index, (sink_attachment, (lower, upper)) in enumerate(
                zip(attachments, intervals)):
            if (not isinstance(sink_attachment, dict) or
                    set(sink_attachment) != {"name", "kind", "side", "start", "end"}):
                raise CaseConfigError(
                    f"2D heat sink attachment {index} must contain name, kind, side, start, and end"
                )
            if (not isinstance(sink_attachment["name"], str) or
                    not sink_attachment["name"].strip() or
                    sink_attachment["kind"] != "sink" or
                    sink_attachment["side"] != "left" or
                    type(sink_attachment["start"]) is not int or
                    type(sink_attachment["end"]) is not int):
                raise CaseConfigError(
                    "2D heat realization must preserve each sink on the left boundary"
                )
            selected_rows = [
                row for row in range(mesh["ny"])
                if lower <= (row + 0.5) / mesh["ny"] <= upper
            ]
            if not selected_rows:
                selected_rows = [min(mesh["ny"] - 1,
                                     max(0, int(0.5 * (lower + upper) * mesh["ny"])))]
            if (sink_attachment["start"] != selected_rows[0] or
                    sink_attachment["end"] != selected_rows[-1]):
                raise CaseConfigError(
                    f"2D heat sink attachment {index} must exactly preserve its configured sink rows"
                )
        if (not _finite_number(resolved["load"]["heat_source"]) or
                resolved["load"]["heat_source"] <= 0.0 or
                not _finite_number(resolved["material"]["thermal_conductivity"]) or
                resolved["material"]["thermal_conductivity"] <= 0.0):
            raise CaseConfigError(
                "2D heat realization requires positive source and conductivity"
            )
    if (realization["enabled"] and not heat_3d_realization and
            not heat_2d_realization and not mbb_2d_realization and
            not gmsh_l_bracket_realization):
        supported_mesh = (
            (dimension == 2 and mesh["type"] == "generated_rectangle") or
            (dimension == 3 and mesh["type"] == "generated_box")
        )
        if not (resolved["physics"] == "elasticity" and
                resolved["benchmark"] == "cantilever" and supported_mesh):
            raise CaseConfigError(
                "realization is currently supported for generated elasticity cantilevers in 2D or 3D"
            )
        if not realization["attachments"]:
            raise CaseConfigError(
                "realization requires at least one support and one load attachment"
            )
        seen_names = set()
        claimed_cells = set()
        attachment_kinds = set()
        for index, attachment in enumerate(realization["attachments"]):
            label = f"realization.attachments[{index}]"
            if not isinstance(attachment, dict):
                raise CaseConfigError(f"{label} must be an object")
            required_fields = (
                {"name", "kind", "side", "start", "end"}
                if dimension == 2 else
                {"name", "kind", "face", "ranges"}
            )
            if set(attachment) != required_fields:
                shape = (
                    "name, kind, side, start, and end" if dimension == 2 else
                    "name, kind, face, and ranges"
                )
                raise CaseConfigError(f"{label} must contain {shape}")
            name = attachment["name"]
            if not isinstance(name, str) or not name.strip() or name in seen_names:
                raise CaseConfigError(f"{label}.name must be a unique non-empty string")
            seen_names.add(name)
            kind = attachment["kind"]
            if kind not in {"support", "load"}:
                raise CaseConfigError(f"{label}.kind must be support or load")
            attachment_kinds.add(kind)
            if dimension == 2:
                side = attachment["side"]
                if side not in {"left", "right", "bottom", "top"}:
                    raise CaseConfigError(
                        f"{label}.side must be left, right, bottom, or top"
                    )
                expected_side = "left" if kind == "support" else "right"
                if side != expected_side:
                    raise CaseConfigError(
                        f"{label} must place {kind} attachments on the {expected_side} boundary"
                    )
                start, end = attachment["start"], attachment["end"]
                if (type(start) is not int or type(end) is not int or start < 0 or
                        end < start):
                    raise CaseConfigError(
                        f"{label}.start and end must be an ordered non-negative integer range"
                    )
                extent = mesh["ny"] if side in {"left", "right"} else mesh["nx"]
                if kind == "support" and (start != 0 or end != extent - 1):
                    raise CaseConfigError(
                        f"{label} must preserve the full-height support boundary "
                        "for solid reanalysis"
                    )
                if end >= extent:
                    raise CaseConfigError(
                        f"{label} range exceeds the {side} boundary cell count"
                    )
                for position in range(start, end + 1):
                    if side == "left":
                        cell = (0, position)
                    elif side == "right":
                        cell = (mesh["nx"] - 1, position)
                    elif side == "bottom":
                        cell = (position, 0)
                    else:
                        cell = (position, mesh["ny"] - 1)
                    if cell in claimed_cells:
                        raise CaseConfigError(
                            f"{label} overlaps another attachment boundary segment"
                        )
                    claimed_cells.add(cell)
            else:
                face = attachment["face"]
                expected_face = "x_min" if kind == "support" else "x_max"
                if face != expected_face:
                    raise CaseConfigError(
                        f"{label} must place {kind} attachments on the {expected_face} face"
                    )
                ranges = attachment["ranges"]
                if not isinstance(ranges, dict) or set(ranges) != {"y", "z"}:
                    raise CaseConfigError(
                        f"{label}.ranges must contain normalized y and z intervals"
                    )
                for axis in ("y", "z"):
                    interval = ranges[axis]
                    if (not isinstance(interval, list) or len(interval) != 2 or
                            any(not _finite_number(value) for value in interval) or
                            not 0.0 <= interval[0] < interval[1] <= 1.0):
                        raise CaseConfigError(
                            f"{label}.ranges.{axis} must be an ordered interval in [0, 1]"
                        )
                    if kind == "support" and interval != [0, 1]:
                        raise CaseConfigError(
                            f"{label} must preserve the full x_min support face"
                        )
                patch = resolved["load"]["patch"]
                patch_keys = ("center_y", "center_z", "width_y", "width_z")
                if any(not _finite_number(patch[key]) for key in patch_keys):
                    raise CaseConfigError(
                        "load.patch values must be finite before 3D realization"
                    )
                if (not 0.0 < patch["width_y"] <= 1.0 or
                        not 0.0 < patch["width_z"] <= 1.0 or
                        not 0.5 * patch["width_y"] <= patch["center_y"] <=
                        1.0 - 0.5 * patch["width_y"] or
                        not 0.5 * patch["width_z"] <= patch["center_z"] <=
                        1.0 - 0.5 * patch["width_z"]):
                    raise CaseConfigError(
                        "load.patch must be a positive region contained in the 3D end face"
                    )
                expected_ranges = {
                    "y": [patch["center_y"] - 0.5 * patch["width_y"],
                          patch["center_y"] + 0.5 * patch["width_y"]],
                    "z": [patch["center_z"] - 0.5 * patch["width_z"],
                          patch["center_z"] + 0.5 * patch["width_z"]],
                }
                if kind == "load" and any(
                    any(not math.isclose(actual, expected, rel_tol=0.0,
                                         abs_tol=1e-12)
                        for actual, expected in zip(ranges[axis], expected_ranges[axis]))
                    for axis in ("y", "z")
                ):
                    raise CaseConfigError(
                        f"{label} ranges must match the cantilever load patch"
                    )
                counts = {"y": mesh["ny"], "z": mesh["nz"]}
                indices = {}
                for axis in ("y", "z"):
                    low, high = ranges[axis]
                    count = counts[axis]
                    indices[axis] = [index for index in range(count)
                                     if low <= (index + 0.5) / count <= high]
                    if not indices[axis]:
                        center = 0.5 * (low + high)
                        indices[axis] = [min(count - 1, int(center * count))]
                x = 0 if face == "x_min" else mesh["nx"] - 1
                for y in indices["y"]:
                    for z in indices["z"]:
                        cell = (x, y, z)
                        if cell in claimed_cells:
                            raise CaseConfigError(
                                f"{label} overlaps another attachment boundary region"
                            )
                        claimed_cells.add(cell)
        if attachment_kinds != {"support", "load"}:
            raise CaseConfigError(
                "realization requires at least one support and one load attachment"
            )
        if dimension == 3 and (
            sum(item.get("kind") == "support"
                for item in realization["attachments"] if isinstance(item, dict)) != 1 or
            sum(item.get("kind") == "load"
                for item in realization["attachments"] if isinstance(item, dict)) != 1
        ):
            raise CaseConfigError(
                "3D cantilever realization requires exactly one full support face and one load patch"
            )
    elif (not realization["enabled"] and
          (realization["threshold"] != DEFAULTS["realization"]["threshold"] or
          realization["extrusion_thickness"] !=
          DEFAULTS["realization"]["extrusion_thickness"] or
          realization["solid_polynomial_degree"] !=
          DEFAULTS["realization"]["solid_polynomial_degree"] or
          realization["solid_refinement_level"] !=
          DEFAULTS["realization"]["solid_refinement_level"] or
          realization["units"] != DEFAULTS["realization"]["units"] or
          realization["attachments"])):
        raise CaseConfigError(
            "realization settings require realization.enabled=true"
        )

    material = resolved["material"]
    if (resolved["load"]["vertical_resultant"] is not None and
            not (resolved["physics"] == "elasticity" and
                 resolved["benchmark"] == "l_bracket")):
        raise CaseConfigError(
            "load.vertical_resultant is currently supported only for elasticity l_bracket"
        )
    objective_case = resolved["load"]["objective_case"]
    aggregation = resolved["load"]["aggregation"]
    if aggregation == "single":
        if (resolved["physics"] != "elasticity" or not isinstance(objective_case, str) or
                not any(isinstance(load, dict) and load.get("name") == objective_case
                        for load in resolved["load"]["cases"])):
            raise CaseConfigError("single aggregation requires load.objective_case naming an elasticity load")
    elif objective_case is not None:
        raise CaseConfigError("load.objective_case requires single aggregation")
    elif aggregation not in ("weighted_sum", "worst_case"):
        raise CaseConfigError("load.aggregation must be weighted_sum or worst_case, "
                              "or single for a named 2D elasticity objective")
    if resolved["physics"] == "elasticity":
        if gmsh_l_bracket and resolved["load"]["cases"]:
            loads = resolved["load"]["cases"]
            limits = resolved["constraints"]
            if (len(loads) != 2 or aggregation != "single" or
                    "vertical_resultant" in case.get("load", {}) or len(limits) != 2 or
                    {c.get("type") for c in limits} not in (
                        {"ks_maximum_von_mises_stress", "displacement_projection"},
                        {"ks_maximum_von_mises_stress", "displacement_magnitude"})):
                raise CaseConfigError("Gmsh scoped loads require two named resultants, a single "
                                      "objective and separate stress and displacement constraints")
            names = []
            for load in loads:
                if (not isinstance(load, dict) or set(load) != {"name", "resultant"} or
                        not isinstance(load["name"], str) or
                        re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", load["name"]) is None or
                        not isinstance(load["resultant"], list) or len(load["resultant"]) != 2 or
                        not all(_finite_number(v) for v in load["resultant"]) or
                        not any(load["resultant"])):
                    raise CaseConfigError("Gmsh load cases require unique names and finite nonzero resultants")
                names.append(load["name"])
            primary = objective_case
            stress = next(c for c in limits if c["type"] == "ks_maximum_von_mises_stress")
            displacement = next(c for c in limits if c["type"].startswith("displacement_"))
            if (len(set(names)) != 2 or primary not in names or stress.get("load_case") != primary or
                    displacement.get("load_case") != next(n for n in names if n != primary)):
                raise CaseConfigError("Gmsh stress and displacement must select distinct named loads; "
                                      "compliance selects the stress load")
            first = loads[names.index(primary)]["resultant"]
            resolved["load"]["vertical_resultant"] = first[1]
        if aggregation in ("worst_case", "single") and not (
                (resolved["dimension"] == 2 or
                 (resolved["dimension"] == 3 and aggregation == "single" and
                  "displacement_constraint_3d" in resolved)) and
                (resolved["benchmark"] == "cantilever" or
                 (gmsh_l_bracket and aggregation == "single")) and
                resolved["formulation"] == "NAND" and resolved["run_mode"] == "optimization" and
                resolved["optimizer"] in {"OC", "MMA", "GCMMA"} and
                len(resolved["load"]["cases"]) >= 2 and not resolved["domain_regions"]):
            raise CaseConfigError(
                "worst-case elasticity or named compliance requires a 2D NAND cantilever "
                "or a 3D named displacement-constraint case, "
                "multiple loads, and no domain regions"
            )
        if not _finite_number(material["young_modulus"]) or material["young_modulus"] <= 0:
            raise CaseConfigError("material.young_modulus must be positive and finite")
        if not _finite_number(material["poisson_ratio"]) or not (
            -1.0 < material["poisson_ratio"] < 0.5
        ):
            raise CaseConfigError("material.poisson_ratio must be between -1 and 0.5")
        if resolved["benchmark"] in {"mbb_half", "mbb_full"}:
            if not _finite_number(resolved["load"]["point_force"]) or not (
                resolved["load"]["point_force"] < 0
            ):
                raise CaseConfigError("load.point_force must be finite and negative")
        elif resolved["benchmark"] == "l_bracket":
            if (not _finite_number(resolved["load"]["vertical_resultant"]) or
                    (not resolved["load"]["cases"] and
                     resolved["load"]["vertical_resultant"] >= 0.0)):
                raise CaseConfigError(
                    "load.vertical_resultant must be finite and negative for l_bracket"
                )
        elif not _finite_number(resolved["load"]["vertical_traction"]):
            raise CaseConfigError("load.vertical_traction must be finite")
        patch = resolved["load"]["patch"]
        for key in ("center_y", "center_z", "width_y", "width_z"):
            if not _finite_number(patch[key]):
                raise CaseConfigError(f"load.patch.{key} must be finite")
        if (not 0.0 < patch["width_y"] <= 1.0 or
                not 0.0 < patch["width_z"] <= 1.0 or
                not 0.5 * patch["width_y"] <= patch["center_y"] <=
                1.0 - 0.5 * patch["width_y"] or
                not 0.5 * patch["width_z"] <= patch["center_z"] <=
                1.0 - 0.5 * patch["width_z"]):
            raise CaseConfigError(
                "load.patch must be a positive region contained in the cantilever end face"
            )
        load_cases = resolved["load"]["cases"]
        if load_cases and not gmsh_l_bracket:
            if (resolved["dimension"] not in (2, 3) or
                    resolved["benchmark"] != "cantilever"):
                raise CaseConfigError(
                    "load.cases currently supports 2D and 3D elasticity cantilevers only"
                )
            if len(load_cases) < 2:
                raise CaseConfigError(
                    "load.cases must contain at least two named load cases"
                )
            if "vertical_traction" in case.get("load", {}) or \
                    "patch" in case.get("load", {}):
                raise CaseConfigError(
                    "use either load.cases or the legacy top-level traction and patch"
                )
            names = set()
            total_weight = 0.0
            named_unweighted = (
                aggregation == "single" and bool(objective_case) and
                all(isinstance(load, dict) and "weight" not in load for load in load_cases) and
                all(isinstance(limit, dict) and "load_case" in limit and
                    "load_aggregation" not in limit for limit in resolved["constraints"])
            )
            for index, load_case in enumerate(load_cases):
                vector_traction = (resolved["dimension"] == 3 and
                                   isinstance(load_case, dict) and "traction_vector" in load_case)
                fields = ({"name", "traction_vector", "patch"} if vector_traction else
                          {"name", "vertical_traction", "patch"} if (
                              isinstance(load_case, dict) and "vertical_traction" in load_case
                          ) else {"name", "support", "traction"})
                if not named_unweighted:
                    fields.add("weight")
                if not isinstance(load_case, dict) or set(load_case) != fields:
                    raise CaseConfigError(
                        f"load.cases[{index}] requires named traction fields and weights unless "
                        "all responses select named loads"
                    )
                name = load_case["name"]
                if (not isinstance(name, str) or
                        re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", name) is None or
                        name in names):
                    raise CaseConfigError(
                        f"load.cases[{index}].name must be a unique identifier"
                    )
                names.add(name)
                weight = load_case.get("weight", 1.0)
                if not _finite_number(weight) or weight <= 0.0:
                    raise CaseConfigError(
                        f"load.cases[{index}].weight must be positive and finite"
                    )
                if "support" in load_case:
                    if (resolved["dimension"] != 2 or resolved["formulation"] != "NAND" or
                            resolved["mesh"]["type"] != "generated_rectangle" or
                            resolved["operator_representation"] != "assembled" or
                            resolved["optimizer"] not in ("OC", "MMA", "GCMMA") or
                            resolved["domain_regions"] or realization["enabled"]):
                        raise CaseConfigError("explicit support faces require an assembled generated "
                                              "2D NAND OC, MMA or GCMMA case without regions or realization")
                    faces = ("left", "right", "bottom", "top")
                    traction = load_case["traction"]
                    if (load_case["support"] not in faces or not isinstance(traction, dict) or
                            set(traction) != {"side", "range", "vector"} or
                            traction["side"] not in faces or traction["side"] == load_case["support"]):
                        raise CaseConfigError(f"load.cases[{index}] needs distinct support and "
                                              "traction faces and a range and vector")
                    span, vector = traction["range"], traction["vector"]
                    if (not isinstance(span, list) or len(span) != 2 or
                            not all(_finite_number(v) for v in span) or not 0 <= span[0] < span[1] <= 1):
                        raise CaseConfigError(f"load.cases[{index}].traction.range must lie in [0, 1]")
                    if (not isinstance(vector, list) or len(vector) != 2 or
                            not all(_finite_number(v) for v in vector) or not any(vector)):
                        raise CaseConfigError(f"load.cases[{index}].traction.vector must be a finite "
                                              "nonzero pair")
                    total_weight += weight
                    continue
                if vector_traction:
                    vector = load_case["traction_vector"]
                    if (not isinstance(vector, list) or len(vector) != 3 or
                            not all(_finite_number(v) for v in vector) or not any(vector)):
                        raise CaseConfigError("3D traction_vector must be a finite nonzero triple")
                elif not _finite_number(load_case["vertical_traction"]):
                    raise CaseConfigError(
                        f"load.cases[{index}].vertical_traction must be finite"
                    )
                case_patch = load_case["patch"]
                patch_fields = {"center_y", "width_y"} if resolved[
                    "dimension"] == 2 else {
                        "center_y", "center_z", "width_y", "width_z"
                    }
                if not isinstance(case_patch, dict) or set(case_patch) != patch_fields:
                    raise CaseConfigError(
                        f"load.cases[{index}].patch must contain "
                        + ", ".join(sorted(patch_fields))
                    )
                axes = ("y",) if resolved["dimension"] == 2 else ("y", "z")
                for axis in axes:
                    center = case_patch[f"center_{axis}"]
                    width = case_patch[f"width_{axis}"]
                    if (not _finite_number(center) or not _finite_number(width) or
                            not 0.0 < width <= 1.0 or
                            not 0.5 * width <= center <= 1.0 - 0.5 * width):
                        raise CaseConfigError(
                            f"load.cases[{index}].patch {axis} interval must be inside [0, 1]"
                        )
                total_weight += weight
            if not named_unweighted and not math.isclose(total_weight, 1.0, rel_tol=0.0, abs_tol=1e-10):
                raise CaseConfigError("load.cases weights must sum to one")
    else:
        if (resolved["load"]["aggregation"] == "worst_case" and
                not resolved["load"]["cases"]):
            raise CaseConfigError(
                "load.aggregation=worst_case requires heat load.cases"
            )
        if not _finite_number(material["thermal_conductivity"]) or material[
            "thermal_conductivity"
        ] <= 0:
            raise CaseConfigError(
                "material.thermal_conductivity must be positive and finite"
            )
        heat_source = resolved["load"]["heat_source"]
        source_measure = mesh.get("active_domain_measure")
        if source_measure is None:
            source_measure = mesh["width"] * mesh["height"]
            if dimension == 3:
                source_measure *= mesh["depth"]
        def face_input(values):
            lengths = {"x": mesh["width"], "y": mesh["height"]}
            if dimension == 3:
                lengths["z"] = mesh["depth"]
            return sum(value * math.prod(length for axis, length in lengths.items()
                                         if axis != face[0])
                       for face, value in values.items())

        if not _finite_number(heat_source) or heat_source < 0 or (dimension == 3 and heat_source == 0):
            raise CaseConfigError("heat_source must be finite and nonnegative, and positive in 3D")
        total_heat_input = (heat_source * source_measure +
                            mesh.get("gmsh_boundary_flux_integral", 0.0) +
                            face_input(fluxes))
        if (not _finite_number(total_heat_input) or
                total_heat_input <= 0.0):
            raise CaseConfigError(
                "heat cases require positive net integrated heat input"
            )
        load_cases = resolved["load"]["cases"]
        if load_cases:
            if (resolved["benchmark"] not in {
                    "volume_to_sink", "uniform_square_center_sink"
                } or response["type"] != "thermal_compliance"):
                raise CaseConfigError(
                    "heat load.cases currently requires a thermal_compliance volume_to_sink response"
                )
            if ("heat_source" in case.get("load", {}) or
                    "source_regions" in case.get("load", {}) or
                    "sampled_source" in case.get("load", {})):
                raise CaseConfigError(
                    "use either heat load.cases or top-level heat_source/source_regions/sampled_source"
                )
            if len(load_cases) < 2:
                raise CaseConfigError(
                    "heat load.cases must contain at least two named cases"
                )
            names = set()
            total_weight = 0.0
            axes = ("x", "y") if dimension == 2 else ("x", "y", "z")
            for index, load_case in enumerate(load_cases):
                label = f"load.cases[{index}]"
                required_case_fields = {
                    "name", "weight", "heat_source", "source_regions"
                }
                if (not isinstance(load_case, dict) or
                        not required_case_fields.issubset(load_case) or
                        set(load_case) - required_case_fields -
                        {"sink_patch", "sampled_source", "boundary_fluxes"}):
                    raise CaseConfigError(
                        f"{label} must contain name, weight, heat_source, source_regions, "
                        "and optional sink_patch, sampled_source or boundary_fluxes"
                    )
                name = load_case["name"]
                if (not isinstance(name, str) or
                        re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", name) is None or
                        name in names):
                    raise CaseConfigError(f"{label}.name must be a unique identifier")
                names.add(name)
                if not _finite_number(load_case["weight"]) or load_case["weight"] <= 0:
                    raise CaseConfigError(f"{label}.weight must be positive and finite")
                if not _finite_number(load_case["heat_source"]) or load_case["heat_source"] <= 0:
                    raise CaseConfigError(f"{label}.heat_source must be positive and finite")
                if "boundary_fluxes" in load_case:
                    fluxes = load_case["boundary_fluxes"]
                    validate_face_fluxes(fluxes, f"{label}.boundary_fluxes")
                    net_heat = load_case["heat_source"] * source_measure + face_input(fluxes)
                    if not _finite_number(net_heat) or net_heat <= 0:
                        raise CaseConfigError(f"{label} must inject positive net heat")
                regions = load_case["source_regions"]
                if not isinstance(regions, list):
                    raise CaseConfigError(f"{label}.source_regions must be a list")
                _validate_sampled_source(
                    load_case.get("sampled_source"), case_path,
                    f"{label}.sampled_source", dimension, resolved["physics"],
                    resolved["mesh"]["type"], regions,
                )
                if "sink_patch" in load_case:
                    sink_patch = load_case["sink_patch"]
                    if (not isinstance(sink_patch, dict) or
                            set(sink_patch) != {"face", "ranges"} or
                            sink_patch["face"] != "x_min"):
                        raise CaseConfigError(
                            f"{label}.sink_patch must contain face=x_min and ranges"
                        )
                    expected_sink_axes = {"y"} if dimension == 2 else {"y", "z"}
                    ranges = sink_patch["ranges"]
                    if not isinstance(ranges, dict) or set(ranges) != expected_sink_axes:
                        raise CaseConfigError(
                            f"{label}.sink_patch.ranges must contain exactly "
                            f"{', '.join(sorted(expected_sink_axes))}"
                        )
                    for axis in sorted(expected_sink_axes):
                        interval = ranges[axis]
                        if (not isinstance(interval, list) or len(interval) != 2 or
                                not all(_finite_number(value) for value in interval) or
                                not 0.0 <= interval[0] < interval[1] <= 1.0):
                            raise CaseConfigError(
                                f"{label}.sink_patch.ranges.{axis} must be ordered inside [0, 1]"
                            )
                region_names = set()
                for region_index, source_region in enumerate(regions):
                    region_label = f"{label}.source_regions[{region_index}]"
                    if not isinstance(source_region, dict) or set(source_region) != {
                        "name", "bounds", "intensity"
                    }:
                        raise CaseConfigError(
                            f"{region_label} must contain exactly name, bounds, and intensity"
                        )
                    region_name = source_region["name"]
                    if (not isinstance(region_name, str) or not region_name.strip() or
                            region_name in region_names):
                        raise CaseConfigError(
                            f"{region_label}.name must be non-empty and unique"
                        )
                    region_names.add(region_name)
                    if not _finite_number(source_region["intensity"]) or \
                            source_region["intensity"] <= 0:
                        raise CaseConfigError(
                            f"{region_label}.intensity must be positive and finite"
                        )
                    bounds = source_region["bounds"]
                    if not isinstance(bounds, dict) or set(bounds) != set(axes):
                        raise CaseConfigError(
                            f"{region_label}.bounds must contain exactly axes {', '.join(axes)}"
                        )
                    for axis in axes:
                        interval = bounds[axis]
                        if (not isinstance(interval, list) or len(interval) != 2 or
                                not all(_finite_number(value) for value in interval) or
                                not 0.0 <= interval[0] < interval[1] <= 1.0):
                            raise CaseConfigError(
                                f"{region_label}.bounds.{axis} must be ordered inside [0, 1]"
                            )
                total_weight += load_case["weight"]
            if not math.isclose(total_weight, 1.0, rel_tol=0.0, abs_tol=1e-10):
                raise CaseConfigError("heat load.cases weights must sum to one")
        if resolved["benchmark"] == "uniform_square_center_sink":
            if explicit_sinks:
                if any(sink["width_y"] >= 1.0 for sink in resolved["load"]["sinks"]):
                    raise CaseConfigError(
                        "load.sinks must contain finite sink intervals for this benchmark"
                    )
            else:
                sink = resolved["load"]["sink"]
                for key in ("center_y", "width_y"):
                    if not _finite_number(sink[key]):
                        raise CaseConfigError(f"load.sink.{key} must be finite")
                if (not 0.0 < sink["width_y"] < 1.0 or
                        not 0.5 * sink["width_y"] <= sink["center_y"] <=
                        1.0 - 0.5 * sink["width_y"]):
                    raise CaseConfigError(
                        "load.sink must be a finite interval contained in the edge"
                    )

    optimization = resolved["optimization"]
    if type(optimization["mma_line_search"]) is not bool or (
            optimization["mma_line_search"] and not (
                resolved["dimension"] == 3 and resolved["physics"] == "elasticity" and
                resolved["benchmark"] == "cantilever" and resolved["optimizer"] == "MMA" and
                resolved["formulation"] == "NAND" and resolved["run_mode"] == "optimization" and
                resolved["response"]["type"] == "compliance" and
                optimization["design_filter"] in ("two_field_density", "three_field_projected") and
                not optimization["spectral_gradient"] and not resolved["load"]["cases"] and
                not resolved["domain_regions"] and not resolved["constraints"])):
        raise CaseConfigError("MMA line search requires unconstrained 3D cantilever compliance")
    if type(optimization["mma_scaled_regularization"]) is not bool or (
            optimization["mma_scaled_regularization"] and not (
                resolved["dimension"] == 3 and resolved["physics"] == "elasticity" and
                resolved["benchmark"] == "cantilever" and resolved["optimizer"] == "MMA" and
                resolved["formulation"] == "NAND" and resolved["run_mode"] == "optimization" and
                resolved["response"]["type"] == "compliance" and
                optimization["design_filter"] in ("two_field_density", "three_field_projected") and
                not optimization["spectral_gradient"] and not resolved["load"]["cases"] and
                not resolved["domain_regions"] and not resolved["constraints"])):
        raise CaseConfigError("scaled MMA regularization requires unconstrained 3D cantilever compliance")
    if type(optimization["spectral_quasi_newton"]) is not bool or (
            optimization["spectral_quasi_newton"] and
            (not optimization["spectral_gradient"] or optimization["spectral_density_metric"])):
        raise CaseConfigError("spectral quasi-Newton requires spectral gradient without density metric")
    if type(optimization["spectral_density_metric"]) is not bool or (
            optimization["spectral_density_metric"] and not optimization["spectral_gradient"]):
        raise CaseConfigError("spectral density metric requires spectral gradient")
    if type(optimization["spectral_gradient"]) is not bool:
        raise CaseConfigError("optimization.spectral_gradient must be boolean")
    if optimization["spectral_gradient"] and not (
            optimization["oc_line_search"] and optimization["design_filter"] in
            ("two_field_density", "three_field_projected")):
        raise CaseConfigError("spectral gradient requires density-filtered OC line search")
    if type(optimization["oc_line_search"]) is not bool:
        raise CaseConfigError("optimization.oc_line_search must be boolean")
    if optimization["oc_line_search"] and not (
            ((resolved["physics"] == "heat" and
              resolved["benchmark"] in ("volume_to_sink", "uniform_square_center_sink") and
              resolved["response"]["type"] == "thermal_compliance") or
             (resolved["physics"] == "elasticity" and resolved["benchmark"] == "cantilever" and
              resolved["response"]["type"] == "compliance" and not resolved["load"]["cases"])) and
            ((resolved["dimension"] == 2 and resolved["mesh"]["type"] == "generated_rectangle") or
             (resolved["dimension"] == 3 and resolved["physics"] == "elasticity" and
              resolved["mesh"]["type"] == "generated_box" and optimization["spectral_gradient"] and
              not optimization["spectral_density_metric"] and
              (optimization["design_filter"] == "two_field_density" or
               (optimization["design_filter"] == "three_field_projected" and
                optimization["regularization_type"] == "phase_field")))) and
            resolved["formulation"] == "NAND" and resolved["optimizer"] == "OC" and
            resolved["run_mode"] == "optimization" and
            optimization["design_filter"] in ("two_field_density", "three_field_projected") and
            (optimization["regularization_type"] == "none" or
             (optimization["spectral_gradient"] and
              optimization["design_filter"] == "three_field_projected" and
              optimization["regularization_type"] == "phase_field" and
              (resolved["dimension"] == 3 or optimization["spectral_quasi_newton"]) and
              optimization["regularization_continuation_iterations"] == 0)) and
            optimization["penalty_continuation_iterations"] == 0 and
            optimization["ramp_parameter_continuation_iterations"] == 0 and
            optimization["projection_beta_continuation_iterations"] == 0 and
            not resolved["domain_regions"] and not resolved["constraints"]):
        raise CaseConfigError("OC line search requires supported fixed density-filtered compliance without regions or constraints")
    volume_fraction = optimization["volume_fraction"]
    if not _finite_number(volume_fraction) or not 0.001 < volume_fraction <= 1.0:
        raise CaseConfigError("optimization.volume_fraction must be in (0.001, 1]")
    if resolved["run_mode"] not in {"optimization", "fixed_density_reference"}:
        raise CaseConfigError(
            "run_mode must be optimization or fixed_density_reference"
        )
    until_converged = optimization["iterations"] == "until-converged"
    if until_converged and not (
            resolved["run_mode"] == "optimization" and
            ((resolved["dimension"] == 3 and resolved["physics"] == "elasticity") or
             (resolved["dimension"] == 2 and optimization["spectral_quasi_newton"])) and
            optimization["spectral_gradient"] is True and
            _finite_number(optimization["change_tolerance"]) and
            0 < optimization["change_tolerance"] < 1):
        raise CaseConfigError("until-converged requires 3D spectral elasticity or 2D spectral "
                              "quasi-Newton and a positive change tolerance")
    if not until_converged and (type(optimization["iterations"]) is not int or optimization["iterations"] < 0):
        raise CaseConfigError("optimization.iterations must be a non-negative integer or until-converged")
    if resolved["run_mode"] == "optimization" and optimization["iterations"] == 0:
        raise CaseConfigError(
            "optimization.iterations must be positive in optimization run mode"
        )
    if (resolved["run_mode"] == "fixed_density_reference" and
            optimization["iterations"] != 0):
        raise CaseConfigError(
            "optimization.iterations must be zero in fixed_density_reference mode"
        )
    if optimization["design_filter"] not in {
        "identity", "one_field_sensitivity", "two_field_density",
        "three_field_projected"
    }:
        raise CaseConfigError(
            "optimization.design_filter must be identity, one_field_sensitivity, "
            "two_field_density, or three_field_projected"
        )
    if (not isinstance(optimization["filter_storage"], str) or
            optimization["filter_storage"] not in {"csr", "on_the_fly"}):
        raise CaseConfigError(
            "optimization.filter_storage must be csr or on_the_fly"
        )
    if not _finite_number(optimization["projection_threshold"]) or not (
        0.0 < optimization["projection_threshold"] < 1.0
    ):
        raise CaseConfigError(
            "optimization.projection_threshold must be between 0 and 1"
        )
    projection_mode = optimization["projection_mode"]
    if projection_mode not in {"single", "robust_three_field"}:
        raise CaseConfigError(
            "optimization.projection_mode must be single or robust_three_field"
        )
    offset = optimization["projection_threshold_offset"]
    if not _finite_number(offset) or not 0.0 < offset < 0.5:
        raise CaseConfigError(
            "optimization.projection_threshold_offset must be in (0, 0.5)"
        )
    if projection_mode == "robust_three_field":
        if optimization["design_filter"] != "three_field_projected":
            raise CaseConfigError(
                "robust projection requires design_filter=three_field_projected"
            )
        if not (0.0 < optimization["projection_threshold"] - offset and
                optimization["projection_threshold"] + offset < 1.0):
            raise CaseConfigError(
                "robust projection thresholds must lie strictly between zero and one"
            )
    elif offset != DEFAULTS["optimization"]["projection_threshold_offset"]:
        raise CaseConfigError(
            "projection_threshold_offset requires projection_mode=robust_three_field"
        )
    regularization_type = optimization["regularization_type"]
    if regularization_type not in {
        "none", "gradient", "double_well", "phase_field"
    }:
        raise CaseConfigError(
            "optimization.regularization_type must be none, gradient, "
            "double_well, or phase_field"
        )
    regularization_weight = optimization["regularization_weight"]
    regularization_weight_final = optimization["regularization_weight_final"]
    regularization_steps = optimization["regularization_continuation_iterations"]
    length_scale = optimization["regularization_length_scale"]
    if not _finite_number(regularization_weight) or not _finite_number(regularization_weight_final):
        raise CaseConfigError(
            "regularization weights must be finite"
        )
    if type(regularization_steps) is not int or regularization_steps < 0:
        raise CaseConfigError("regularization continuation iterations must be a non-negative integer")
    if regularization_steps == 0 and regularization_weight_final != regularization_weight:
        raise CaseConfigError("regularization weight continuation requires positive iterations")
    if not _finite_number(length_scale) or length_scale <= 0.0:
        raise CaseConfigError(
            "optimization.regularization_length_scale must be positive and finite"
        )
    if regularization_type == "none":
        if (regularization_weight != 0.0 or regularization_weight_final != 0.0 or
                regularization_steps != 0 or
                length_scale != DEFAULTS["optimization"]["regularization_length_scale"]):
            raise CaseConfigError(
                "regularization parameters require a selected regularization_type"
            )
    elif regularization_weight <= 0.0 or regularization_weight_final <= 0.0:
        raise CaseConfigError(
            "optimization.regularization_weight must be positive when regularization is enabled"
        )
    for key in ("projection_beta", "projection_beta_final"):
        if not _finite_number(optimization[key]) or optimization[key] <= 0.0:
            raise CaseConfigError(
                f"optimization.{key} must be positive and finite"
            )
    if (type(optimization["projection_beta_continuation_iterations"]) is not int or
            optimization["projection_beta_continuation_iterations"] < 0):
        raise CaseConfigError(
            "optimization.projection_beta_continuation_iterations must be a non-negative integer"
        )
    if (optimization["projection_beta_continuation_iterations"] == 0 and
            optimization["projection_beta_final"] != optimization["projection_beta"]):
        raise CaseConfigError(
            "optimization.projection_beta_final must equal optimization.projection_beta when "
            "projection_beta_continuation_iterations is zero"
        )
    if optimization["design_filter"] != "three_field_projected" and (
        optimization["projection_threshold"] != 0.5 or
        optimization["projection_beta"] != 1.0 or
        optimization["projection_beta_final"] != 1.0 or
        optimization["projection_beta_continuation_iterations"] != 0
    ):
        raise CaseConfigError(
            "projection settings require design_filter=three_field_projected"
        )
    if optimization["design_filter"] == "identity":
        if optimization["filter_radius"] != 0.0:
            raise CaseConfigError(
                "identity design mapping requires filter_radius=0"
            )
    elif not _finite_number(optimization["filter_radius"]) or optimization["filter_radius"] <= 0:
        raise CaseConfigError("optimization.filter_radius must be positive and finite")
    for key in ("move_limit",):
        if not _finite_number(optimization[key]) or optimization[key] <= 0:
            raise CaseConfigError(f"optimization.{key} must be positive and finite")
    if not _finite_number(optimization["penalty"]) or optimization["penalty"] <= 0:
        raise CaseConfigError("optimization.penalty must be positive and finite")
    if not _finite_number(optimization["penalty_final"]) or optimization["penalty_final"] <= 0:
        raise CaseConfigError("optimization.penalty_final must be positive and finite")
    if (not isinstance(optimization["material_interpolation"], str) or
            optimization["material_interpolation"] not in {"SIMP", "RAMP"}):
        raise CaseConfigError(
            "optimization.material_interpolation must be SIMP or RAMP"
        )
    if not _finite_number(optimization["ramp_parameter"]) or optimization["ramp_parameter"] < 0:
        raise CaseConfigError(
            "optimization.ramp_parameter must be non-negative and finite"
        )
    if not _finite_number(optimization["ramp_parameter_final"]) or optimization["ramp_parameter_final"] < 0:
        raise CaseConfigError(
            "optimization.ramp_parameter_final must be non-negative and finite"
        )
    if (type(optimization["ramp_parameter_continuation_iterations"]) is not int or
            optimization["ramp_parameter_continuation_iterations"] < 0):
        raise CaseConfigError(
            "optimization.ramp_parameter_continuation_iterations must be a non-negative integer"
        )
    if (optimization["ramp_parameter_continuation_iterations"] == 0 and
            optimization["ramp_parameter_final"] != optimization["ramp_parameter"]):
        raise CaseConfigError(
            "optimization.ramp_parameter_final must equal optimization.ramp_parameter when "
            "ramp_parameter_continuation_iterations is zero"
        )
    if (type(optimization["penalty_continuation_iterations"]) is not int or
            optimization["penalty_continuation_iterations"] < 0):
        raise CaseConfigError(
            "optimization.penalty_continuation_iterations must be a non-negative integer"
        )
    if (optimization["penalty_continuation_iterations"] == 0 and
            optimization["penalty_final"] != optimization["penalty"]):
        raise CaseConfigError(
            "optimization.penalty_final must equal optimization.penalty when "
            "penalty_continuation_iterations is zero"
        )
    if not _finite_number(optimization["minimum_density"]) or not (
        0.0 <= optimization["minimum_density"] < volume_fraction
    ):
        raise CaseConfigError(
            "optimization.minimum_density must be in [0, volume_fraction)"
        )
    if not _finite_number(optimization["minimum_stiffness_ratio"]) or not (
        0.0 < optimization["minimum_stiffness_ratio"] < 1.0
    ):
        raise CaseConfigError(
            "optimization.minimum_stiffness_ratio must be between 0 and 1"
        )
    if (resolved["physics"] == "heat" and
            optimization["minimum_stiffness_ratio"] != 1e-3):
        raise CaseConfigError(
            "optimization.minimum_stiffness_ratio is elasticity-only; "
            "use optimization.minimum_conductivity_ratio for heat"
        )
    if not _finite_number(optimization["minimum_conductivity_ratio"]) or not (
        0.0 < optimization["minimum_conductivity_ratio"] < 1.0
    ):
        raise CaseConfigError(
            "optimization.minimum_conductivity_ratio must be between 0 and 1"
        )
    if (resolved["physics"] == "elasticity" and
            optimization["minimum_conductivity_ratio"] != 1e-3):
        raise CaseConfigError(
            "optimization.minimum_conductivity_ratio is heat-only"
        )
    if not _finite_number(optimization["change_tolerance"]) or not (
        0.0 <= optimization["change_tolerance"] < 1.0
    ):
        raise CaseConfigError("optimization.change_tolerance must be in [0, 1)")
    if optimization["move_limit"] > 1.0:
        raise CaseConfigError("optimization.move_limit must be at most 1")

    if not isinstance(resolved["outputs"]["directory"], str) or not resolved[
        "outputs"
    ]["directory"].strip():
        raise CaseConfigError("outputs.directory must be a non-empty string")
    if not isinstance(resolved["outputs"]["density_field"], str) or resolved[
        "outputs"
    ]["density_field"] not in {"final", "none"}:
        raise CaseConfigError("outputs.density_field must be final or none")
    report_maximum_von_mises_stress = resolved["outputs"][
        "report_maximum_von_mises_stress"
    ]
    if type(report_maximum_von_mises_stress) is not bool:
        raise CaseConfigError(
            "outputs.report_maximum_von_mises_stress must be a boolean"
        )
    if report_maximum_von_mises_stress and not (
            resolved["physics"] == "elasticity" and
            resolved["dimension"] == 2 and
            resolved["benchmark"] == "cantilever" and
            resolved["formulation"] == "NAND" and
            resolved["run_mode"] == "optimization" and
            resolved["mesh"]["type"] == "generated_rectangle" and
            resolved["response"]["type"] == "compliance" and
            resolved["discretization"]["kinematics"] == "plane_strain" and
            not resolved["domain_regions"]):
        raise CaseConfigError(
            "outputs.report_maximum_von_mises_stress currently requires a generated 2D plane-strain NAND elasticity cantilever compliance optimization without domain_regions"
        )
    if (gmsh_l_bracket and resolved["domain_regions"] and
            1 in mesh["domain_role_codes_yx"] and
            bracket_filtered_volume(mesh, optimization) > optimization["volume_fraction"] + 1e-12):
        raise CaseConfigError("fixed Gmsh cells make the filtered volume target infeasible")

    initial_design_file = optimization["initial_design_file"]
    if initial_design_file is not None:
        heat_restart = (
            resolved["physics"] == "heat" and
            resolved["formulation"] == "NAND" and
            resolved["benchmark"] == "volume_to_sink" and
            resolved["response"]["type"] == "thermal_compliance")
        elasticity_restart = (
            resolved["physics"] == "elasticity" and
            resolved["dimension"] == 3 and
            resolved["formulation"] == "NAND" and
            resolved["benchmark"] == "cantilever" and
            resolved["response"]["type"] == "compliance")
        elasticity_2d_warm_start = (
            resolved["physics"] == "elasticity" and resolved["dimension"] == 2 and
            resolved["formulation"] == "NAND" and resolved["benchmark"] == "cantilever" and
            resolved["mesh"]["type"] == "generated_rectangle" and
            resolved["optimizer"] == "MMA" and not resolved["domain_regions"] and
            optimization["regularization_type"] == "none" and
            optimization["design_filter"] == "two_field_density")
        elasticity_sand_restart = (
            resolved["physics"] == "elasticity" and
            resolved["dimension"] == 2 and
            resolved["formulation"] == "SAND" and
            resolved["optimizer"] == "SAND_SQP" and
            resolved["benchmark"] == "cantilever" and
            resolved["mesh"]["type"] == "generated_rectangle" and
            resolved["response"]["type"] == "compliance" and
            resolved["discretization"]["kinematics"] == "plane_strain" and
            not resolved["domain_regions"])
        gmsh_bracket_restart = (
            resolved["physics"] == "elasticity" and resolved["dimension"] == 2 and
            resolved["formulation"] == "NAND" and resolved["benchmark"] == "l_bracket" and
            resolved["mesh"]["type"] == "gmsh" and resolved["run_mode"] == "optimization")
        if (not (heat_restart or elasticity_restart or elasticity_2d_warm_start or
                 elasticity_sand_restart or gmsh_bracket_restart) or
                (resolved["run_mode"] != "optimization" and
                 not (elasticity_restart and
                      resolved["run_mode"] == "fixed_density_reference"))):
            raise CaseConfigError(
                "optimization.initial_design_file requires a supported heat, elasticity cantilever, or Gmsh L-bracket optimization"
            )
        if (not isinstance(initial_design_file, str) or
                not initial_design_file.strip() or
                Path(initial_design_file).is_absolute()):
            raise CaseConfigError(
                "optimization.initial_design_file must be a case-relative JSON path"
            )
        initial_path = (case_path.parent / initial_design_file).resolve()
        try:
            if initial_path.stat().st_size > 64 * 1024 * 1024:
                raise CaseConfigError(
                    "initial design JSON must be at most 64 MiB"
                )
            initial_data = json.loads(initial_path.read_text(encoding="utf-8"))
        except CaseConfigError:
            raise
        except (OSError, json.JSONDecodeError, UnicodeError) as error:
            raise CaseConfigError(f"cannot read initial design JSON: {error}") from error
        identity, design_count, order = heat_design_domain_identity(
            resolved, case_path)
        required_fields = {
            "schema_version", "dimension", "effective_subdivisions",
            "design_order", "design_domain_identity", "values",
        }
        if not isinstance(initial_data, dict) or set(initial_data) != required_fields:
            raise CaseConfigError(
                "initial design JSON must contain the version, mesh identity, order, and values fields"
            )
        if initial_data["schema_version"] != 1:
            raise CaseConfigError("unsupported initial design schema version")
        if (initial_data["dimension"] != resolved["dimension"] or
                initial_data["effective_subdivisions"] !=
                resolved["mesh"]["effective_subdivisions"][:resolved["dimension"]] or
                initial_data["design_order"] != order or
                initial_data["design_domain_identity"] != identity):
            raise CaseConfigError(
                "initial design mesh, role map, or structured cell ordering does not match this case"
            )
        values = initial_data["values"]
        if not isinstance(values, list) or len(values) != design_count:
            raise CaseConfigError(
                f"initial design must contain exactly {design_count} active design values"
            )
        minimum_density = optimization["minimum_density"]
        if any(not _finite_number(value) or
               not minimum_density <= value <= 1.0 for value in values):
            raise CaseConfigError(
                "initial design values must be finite and within [minimum_density, 1]"
            )
    return resolved


def _finite_number(value):
    return isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(value)
