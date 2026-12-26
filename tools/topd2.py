"""TO_D2 command-line utilities."""

import argparse
import csv
import hashlib
import json
import math
import shutil
import subprocess
import sys
import tempfile
from copy import deepcopy
from pathlib import Path

from case_config import (CaseConfigError, heat_design_domain_identity, load_body_force_grid,
                         load_case, optimizer_capabilities,
                         structured_design_domain_identity)
from gmsh_mesh import GmshMeshError, inspect_gmsh

REALIZATION_PATH = Path(__file__).resolve().parents[1] / "realization"
sys.path.insert(0, str(REALIZATION_PATH))
from boundary_attachments import BoundaryAttachment  # noqa: E402
from boundary_attachments_3d import BoundaryAttachment3D  # noqa: E402
from density_input import DensityGrid2D  # noqa: E402
from density_grid_3d import DensityGrid3D, read_vtu_density_3d  # noqa: E402
from realization_pipeline import (  # noqa: E402
    realize_gmsh_active_density_to_solid,
    realize_vtu_to_mbb_full_solid,
    realize_vtu_to_mbb_solid,
    realize_vtu_to_solid,
)
from voxel_realization import (  # noqa: E402
    read_voxel_realization_record,
    realize_vtu_to_voxel_solid,
)
from gmsh_density_grid import gmsh_density_grid  # noqa: E402


def _case_realization_attachments(case):
    """Expand inclusive case boundary segments into one-cell grid strips."""
    nx, ny = case["mesh"]["effective_subdivisions"][:2]
    refinement_factor = 1 << case["mesh"]["refinement_level"]
    result = []
    for item in case["realization"]["attachments"]:
        cells = []
        for base_position in range(item["start"], item["end"] + 1):
            for position in range(base_position * refinement_factor,
                                  (base_position + 1) * refinement_factor):
                if item["side"] == "left":
                    cells.append((0, position))
                elif item["side"] == "right":
                    cells.append((nx - 1, position))
                elif item["side"] == "bottom":
                    cells.append((position, 0))
                else:
                    cells.append((position, ny - 1))
        result.append(BoundaryAttachment(
            item["name"], item["kind"], item["side"], tuple(cells)
        ))
    return tuple(result)


def _case_voxel_attachments_3d(case):
    """Convert normalized case face regions into validated 3D tags."""
    return tuple(
        BoundaryAttachment3D(
            item["name"], item["kind"], item["face"],
            {axis: tuple(interval) for axis, interval in item["ranges"].items()},
        )
        for item in case["realization"]["attachments"]
    )


def _realize_density_field(case, density_field, output_prefix, source_run_id=None):
    """Extract a solid and record which robust projection it represents."""
    field = case["outputs"].get("projection_field")
    if field and isinstance(density_field, Path):
        source = density_field.with_suffix(".optimization.json")
        if source.is_file():
            fields = json.loads(source.read_text(encoding="utf-8")).get("projection_fields", {})
            if fields.get("density", "intermediate") != field:
                raise ValueError("saved density and requested projection field disagree")
    result = _extract_density_field(case, density_field, output_prefix, source_run_id)
    if field:
        record_path = Path(str(output_prefix) + ".realization.json")
        record = json.loads(record_path.read_text(encoding="utf-8"))
        record["projection_field"] = field
        record_path.write_text(json.dumps(record, indent=2, sort_keys=True,
                                          allow_nan=False) + "\n", encoding="utf-8")
    return result


def _extract_density_field(case, density_field, output_prefix, source_run_id):
    source_run_id = source_run_id or case["name"]
    output_prefix = Path(output_prefix)
    if case["dimension"] == 3:
        record_path = Path(str(output_prefix) + ".realization.json")
        if not isinstance(density_field, DensityGrid3D):
            density_field = read_vtu_density_3d(density_field)
        mesh = case["mesh"]
        counts = tuple(mesh["effective_subdivisions"])
        origin = tuple(mesh["origin"])
        lengths = tuple(mesh[k] for k in ("width", "height", "depth"))
        if (counts != (density_field.nx, density_field.ny, density_field.nz) or
                any(abs(actual_o-o) > 2e-7*max(abs(o), length) or
                    abs(actual_l-length) > 2e-7*max(abs(o), abs(o+length), length)
                    for o, length, actual_o, actual_l in
                    zip(origin, lengths, density_field.origin, density_field.dimensions))):
            raise ValueError("3D density field does not match the case box")
        # VTUs may carry Float32 coordinates. Restore exact case bounds after
        # checking the saved grid so both extraction routes use the same box.
        density_field = DensityGrid3D(*counts, origin,
                                      tuple(h/n for h, n in zip(lengths, counts)),
                                      lengths, density_field.density)
        result = realize_vtu_to_voxel_solid(
            density_field,
            stl_path=Path(str(output_prefix) + ".stl"),
            record_path=record_path,
            mask_path=Path(str(output_prefix) + ".mask.bin"),
            source_run_id=source_run_id,
            units=case["realization"]["units"],
            threshold=case["realization"]["threshold"],
            attachments=_case_voxel_attachments_3d(case),
        )
        read_voxel_realization_record(record_path)
        return result


    if case["physics"] == "elasticity" and case["benchmark"] == "mbb_half":
        return realize_vtu_to_mbb_solid(
            density_field,
            profile_path=Path(str(output_prefix) + ".profile.json"),
            stl_path=Path(str(output_prefix) + ".stl"),
            record_path=Path(str(output_prefix) + ".realization.json"),
            source_run_id=source_run_id,
            units=case["realization"]["units"],
            threshold=case["realization"]["threshold"],
            thickness=case["realization"]["extrusion_thickness"],
            point_force=case["load"]["point_force"],
        )

    if case["physics"] == "elasticity" and case["benchmark"] == "mbb_full":
        return realize_vtu_to_mbb_full_solid(
            density_field,
            profile_path=Path(str(output_prefix) + ".profile.json"),
            stl_path=Path(str(output_prefix) + ".stl"),
            record_path=Path(str(output_prefix) + ".realization.json"),
            source_run_id=source_run_id,
            units=case["realization"]["units"],
            threshold=case["realization"]["threshold"],
            thickness=case["realization"]["extrusion_thickness"],
            point_force=case["load"]["point_force"],
        )

    return realize_vtu_to_solid(
        density_field,
        profile_path=Path(str(output_prefix) + ".profile.json"),
        stl_path=Path(str(output_prefix) + ".stl"),
        record_path=Path(str(output_prefix) + ".realization.json"),
        source_run_id=source_run_id,
        units=case["realization"]["units"],
        threshold=case["realization"]["threshold"],
        thickness=case["realization"]["extrusion_thickness"],
        attachments=_case_realization_attachments(case),
        physics=case["physics"],
    )


def _density_grid_from_memory(case, values):
    """Convert x-fast physical densities into the realization grid convention."""
    mesh = case["mesh"]
    dimension = case["dimension"]
    counts = tuple(mesh["effective_subdivisions"][:dimension])
    dimensions = tuple(mesh[key] for key in ("width", "height", "depth")[:dimension])
    origin = tuple(mesh["origin"])
    if (not isinstance(values, list) or len(values) != math.prod(counts) or
            any(not isinstance(value, (int, float)) or not math.isfinite(value) or
                not 0.0 <= value <= 1.0 for value in values)):
        raise ValueError("compiled optimizer returned invalid physical densities")
    spacing = tuple(length / count for length, count in zip(dimensions, counts))
    nx, ny = counts[:2]
    rows = tuple(tuple(values[y * nx:(y + 1) * nx])
                 for y in range(ny))
    if dimension == 2:
        return DensityGrid2D(nx, ny, origin, spacing, dimensions, rows)
    planes = tuple(
        tuple(tuple(values[(z * ny + y) * nx:(z * ny + y + 1) * nx])
              for y in range(ny))
        for z in range(counts[2])
    )
    return DensityGrid3D(nx, ny, counts[2], origin, spacing, dimensions, planes)


def _material_regions(case):
    """Resolve named materials to multipliers of the default property."""
    table = case["material_table"]
    property_name = "thermal_conductivity" if case["physics"] == "heat" else "young_modulus"
    base = case["material"][property_name]
    return [dict(region, material_scale=(
        table[region["material"]][property_name] / base
        if "material" in region else 1.0),
        **({"poisson_ratio": table[region["material"]]["poisson_ratio"]}
           if case["physics"] == "elasticity" and "material" in region else {}))
        for region in case["domain_regions"]]


def _domain_role_map(case):
    """Build a compact cell-role map from resolved rectangles or boxes."""
    if not case["domain_regions"]:
        return None
    codes = {"design": 0, "nondesign_solid": 1, "nondesign_void": 2}

    if case["mesh"]["type"] == "gmsh":
        nx, ny = case["mesh"]["effective_subdivisions"][:2]
        roles = case["mesh"]["domain_role_codes_yx"]
        if len(roles) != nx * ny:
            raise ValueError("resolved Gmsh role map has an invalid cell count")
        rows_rle = []
        for y in range(ny):
            row = []
            for code in roles[y * nx:(y + 1) * nx]:
                if row and row[-1][0] == code:
                    row[-1][1] += 1
                else:
                    row.append([code, 1])
            rows_rle.append(row)
        return {
            "schema_version": 1,
            "coordinate_units": "case-defined mesh physical units",
            "dimensions_xy": [nx, ny],
            "origin_xy": case["mesh"]["origin"],
            "cell_spacing_xy": case["mesh"]["cell_spacing"],
            "cell_order": "rows increase from mesh-origin y; columns increase from mesh-origin x",
            "role_codes": {str(code): role for role, code in codes.items()},
            "role_counts": {
                role: roles.count(code) for role, code in codes.items()
            },
            "outside_domain_count": nx * ny - case["mesh"]["active_cell_count"] *
                (1 << case["mesh"]["refinement_level"]) ** 2,
            "rows_yx_run_length_encoded": rows_rle,
            "regions": case["domain_regions"],
            "region_materials": {region["name"]: region["material"]
                                 for region in case["domain_regions"] if "material" in region},
            "material_table": case["material_table"],
            "physical_groups": case["mesh"]["gmsh_domain_groups"],
        }

    def encode_row(row):
        runs = []
        for role in row:
            if runs and runs[-1][0] == role:
                runs[-1][1] += 1
            else:
                runs.append([role, 1])
        return runs

    dimension = case["dimension"]
    if dimension == 2:
        nx, ny = case["mesh"]["effective_subdivisions"][:2]
        origin_x, origin_y = case["mesh"]["origin"]
        dx = case["mesh"]["width"] / nx
        dy = case["mesh"]["height"] / ny
        roles = [0] * (nx * ny)
        for region in case["domain_regions"]:
            bounds = region["bounds"]
            x0 = round((bounds["x"][0] - origin_x) / dx)
            x1 = round((bounds["x"][1] - origin_x) / dx)
            y0 = round((bounds["y"][0] - origin_y) / dy)
            y1 = round((bounds["y"][1] - origin_y) / dy)
            role = codes[region["role"]]
            for y in range(y0, y1):
                for x in range(x0, x1):
                    roles[y * nx + x] = role
        rows_rle = [encode_row(roles[y * nx:(y + 1) * nx])
                    for y in range(ny)]
        return {
            "schema_version": 1,
            "coordinate_units": "case-defined mesh physical units",
            "dimensions_xy": [nx, ny],
            "origin_xy": [origin_x, origin_y],
            "cell_spacing_xy": [dx, dy],
            "cell_order": "rows increase from mesh-origin y; columns increase from mesh-origin x",
            "role_codes": {str(code): role for role, code in codes.items()},
            "role_counts": {
                role: roles.count(code) for role, code in codes.items()
            },
            "rows_yx_run_length_encoded": rows_rle,
            "regions": case["domain_regions"],
        }

    if dimension != 3:
        raise ValueError("domain region maps support only 2D and 3D meshes")
    nx, ny, nz = case["mesh"]["effective_subdivisions"][:3]
    origin_x, origin_y, origin_z = case["mesh"]["origin"]
    dx = case["mesh"]["width"] / nx
    dy = case["mesh"]["height"] / ny
    dz = case["mesh"]["depth"] / nz
    roles = [0] * (nx * ny * nz)
    for region in case["domain_regions"]:
        bounds = region["bounds"]
        x0 = round((bounds["x"][0] - origin_x) / dx)
        x1 = round((bounds["x"][1] - origin_x) / dx)
        y0 = round((bounds["y"][0] - origin_y) / dy)
        y1 = round((bounds["y"][1] - origin_y) / dy)
        z0 = round((bounds["z"][0] - origin_z) / dz)
        z1 = round((bounds["z"][1] - origin_z) / dz)
        role = codes[region["role"]]
        for z in range(z0, z1):
            for y in range(y0, y1):
                row_offset = (z * ny + y) * nx
                for x in range(x0, x1):
                    roles[row_offset + x] = role
    layers_rle = [
        [encode_row(roles[(z * ny + y) * nx:(z * ny + y + 1) * nx])
         for y in range(ny)]
        for z in range(nz)
    ]
    return {
        "schema_version": 1,
        "coordinate_units": "case-defined mesh physical units",
        "dimensions_xyz": [nx, ny, nz],
        "origin_xyz": [origin_x, origin_y, origin_z],
        "cell_spacing_xyz": [dx, dy, dz],
        "cell_order": "layers increase from mesh-origin z; rows increase from mesh-origin y; columns increase from mesh-origin x",
        "role_codes": {str(code): role for role, code in codes.items()},
        "role_counts": {
            role: roles.count(code) for role, code in codes.items()
        },
        "layers_zyx_run_length_encoded": layers_rle,
        "regions": case["domain_regions"],
    }


def _volume_bound_measures(bounds, design_fraction, design_material, total_domain, total_material):
    values = {"volume": design_material, "volume_fraction": design_fraction,
              "total_volume": total_material,
              "total_volume_fraction": total_material / total_domain}
    return [{**bound, "value": values[bound["type"]],
             "residual": values[bound["type"]] - bound["upper_bound"]} for bound in bounds]


def _regional_volumes(role_map, design_fraction, minimum_density, bounds=()):
    """Measure physical design volume and the geometric volume of fixed roles."""
    spacing = role_map.get("cell_spacing_xy", role_map.get("cell_spacing_xyz"))
    cell_volume = math.prod(spacing)
    counts = role_map["role_counts"]
    design_domain = counts["design"] * cell_volume
    fixed_solid = counts["nondesign_solid"] * cell_volume
    outside = role_map.get("outside_domain_count", 0) * cell_volume
    keepout = counts["nondesign_void"] * cell_volume - outside
    design_material = design_fraction * design_domain
    result = {
        "schema_version": 1,
        "volume_units": "case mesh length squared" if len(spacing) == 2 else "case mesh length cubed",
        "design_domain": design_domain,
        "design_material": design_material,
        "fixed_solid": fixed_solid,
        "keepout": keepout,
        "total_domain": design_domain + fixed_solid + keepout,
        "total_material": design_material + fixed_solid,
        "keepout_ersatz_density_volume": keepout * minimum_density,
    }
    if bounds:
        result["volume_fraction"] = design_fraction
        result["constraints"] = _volume_bound_measures(
            bounds, design_fraction, design_material, result["total_domain"],
            result["total_material"])
    if outside:
        result["outside_domain"] = outside
        result["outside_domain_ersatz_density_volume"] = outside * minimum_density
    return result


def _generated_volumes(case, fraction, domain=None):
    """Measure material on a uniform structured domain."""
    dimension = case["dimension"]
    keys = ("width", "height") if dimension == 2 else ("width", "height", "depth")
    if domain is None:
        domain = math.prod(case["mesh"][key] for key in keys)
    material = domain * fraction
    measures = _volume_bound_measures(case.get("volume_constraints", []), fraction,
                                      material, domain, material)
    return {
        "schema_version": 1,
        "volume_units": "case mesh length squared" if dimension == 2 else "case mesh length cubed",
        "design_domain": domain,
        "design_material": material,
        "fixed_solid": 0.0,
        "keepout": 0.0,
        "total_domain": domain,
        "total_material": material,
        "keepout_ersatz_density_volume": 0.0,
        "volume_fraction": fraction,
        "constraints": measures,
    }


def _stage_initial_design(case, case_path, output_directory):
    """Copy a validated structured initial field and write its indexed CSV."""
    filename = case["optimization"]["initial_design_file"]
    if filename is None:
        return None, None
    source = (Path(case_path).resolve().parent / filename).resolve()
    document = json.loads(source.read_text(encoding="utf-8"))
    stem = case["name"]
    staged_json = Path(output_directory) / f"{stem}.initial-design.json"
    values_csv = Path(output_directory) / f"{stem}.initial-design.csv"
    shutil.copyfile(source, staged_json)
    with values_csv.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(("active_design_index", "design_value"))
        values = document["values"]
        mesh = case["mesh"]
        if mesh.get("gmsh_design_roles"):
            active = iter(values)
            roles = mesh["domain_role_codes_yx"]
            values = [next(active) if roles[y*mesh["nx"]+x] == 0 else
                      (1. if roles[y*mesh["nx"]+x] == 1 else case["optimization"]["minimum_density"])
                      for x, y in mesh["active_cells_xy"]]
        writer.writerows(enumerate(values))
    return staged_json, values_csv


def _run_l_bracket_stress_3d_pilot(case, args, parser):
    """Run the fixed-geometry 3D stress pilot using a validated case."""
    if args.checkpoint_file or args.resume_from:
        parser.error("3D L-bracket stress pilot does not support checkpoints")
    if any(getattr(args, key) is not None for key in (
            "kkt_failure_snapshot", "kkt_snapshot_qp", "kkt_snapshot_min_iterations",
            "kkt_snapshot")):
        parser.error("3D L-bracket stress pilot does not support KKT snapshots")
    backend = args.backend or case["backend"]
    if case["operator_representation"] == "assembled" and backend != "serial":
        parser.error("assembled 3D L-bracket stress pilot requires the serial backend")
    executable = Path(args.executable)
    if not executable.is_file():
        parser.error(f"application executable not found: {executable}")
    directory = Path(args.output_dir or case["outputs"]["directory"])
    directory.mkdir(parents=True, exist_ok=True)
    prefix = directory / case["name"]
    write_density = (args.density_output or case["outputs"]["density_field"]) != "none"
    resolved = deepcopy(case)
    resolved["backend"] = backend
    solid = resolved["realization"]
    if args.no_realization:
        solid["enabled"] = False
    if solid["enabled"]:
        sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "benchmarks"))
        try:
            from l_bracket_realized_3d import evaluate
        except ModuleNotFoundError as error:
            if error.name not in ("numpy", "scipy"):
                raise
            parser.error("3D L-bracket solid reanalysis requires NumPy and SciPy")
    resolved["outputs"]["directory"] = str(directory)
    resolved["outputs"]["density_field"] = "final" if write_density else "none"
    Path(str(prefix) + ".resolved.json").write_text(
        json.dumps(resolved, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    mesh, opt = case["mesh"], case["optimization"]
    stress_objective = case["response"]["type"] != "compliance"
    stress = case["response"] if stress_objective else case["constraints"][0]
    with tempfile.TemporaryDirectory() as temporary:
        native = Path(temporary) / "pilot"
        command = [
            str(executable), "--l-bracket-stress-3d-pilot", str(native),
            "--nx", str(mesh["nx"]), "--nz", str(mesh["nz"]),
            "--iterations", str(opt["iterations"]),
            "--volume-fraction", str(opt["volume_fraction"]),
            "--filter-radius", str(opt["filter_radius"]),
            "--move-limit", str(opt["move_limit"]),
            "--ks-parameter", str(stress["ks_parameter"]),
            "--operator-representation", case["operator_representation"],
            "--backend", backend,
            "--progress-path", str(prefix) + ".progress.csv",
        ]
        displacement = next((c for c in case["constraints"] if c["type"] == "displacement_magnitude"), None)
        if displacement:
            primary = next(load["resultant"] for load in case["load"]["cases"]
                           if load["name"] == case["load"]["objective_case"])
            for axis, force in zip("xyz", primary):
                command.extend(["--primary-resultant-" + axis, str(force)])
            resultant = next(load["resultant"] for load in case["load"]["cases"]
                             if load["name"] == displacement["load_case"])
            command.extend(["--secondary-displacement-bound", str(displacement["upper_bound"]),
                            "--secondary-displacement-scale", str(displacement["scale"])])
            for axis, force in zip("xyz", resultant):
                command.extend(["--secondary-resultant-" + axis, str(force),
                                "--secondary-point-" + axis, str(displacement["point"][axis])])
        initial_file = case["optimization"].get("initial_design_file")
        if opt.get("stationarity_tolerance") is not None:
            command.extend(["--stationarity-tolerance", str(opt["stationarity_tolerance"])])
        if opt.get("stationarity_metric") == "unit_step_projection":
            command.extend(["--projected-kkt-stop", "true"])
        if initial_file:
            source = (Path(args.case).resolve().parent / initial_file).resolve()
            if not source.is_file() or source.stat().st_size > 64 * 1024 * 1024:
                parser.error("3D bracket initial design must be a CSV file at most 64 MiB")
            staged = Path(str(prefix) + ".initial-design.csv").resolve()
            if source != staged:
                shutil.copyfile(source, staged)
            resolved["optimization"]["initial_design_file"] = staged.name
            Path(str(prefix) + ".resolved.json").write_text(
                json.dumps(resolved, indent=2, sort_keys=True) + "\n", encoding="utf-8")
            command.extend(["--initial-design-csv", str(staged)])
        if case["operator_representation"] == "matrix_free":
            command.extend(["--solver-tolerance", str(case["solver_options"]["relative_tolerance"]),
                            "--solver-max-iterations", str(case["solver_options"]["maximum_iterations"])])
        if stress_objective:
            command.extend(["--stress-objective", "true"])
        else:
            command.extend([
                "--stress-lower-bound" if stress["type"] == "ks_minimum_principal_stress"
                else "--stress-upper-bound",
                str(stress.get("lower_bound", stress.get("upper_bound"))),
                "--stress-scale", str(stress["scale"]),
            ])
        if stress.get("aggregation"):
            command.extend(["--stress-aggregation", stress["aggregation"]])
        measure = {
            "ks_maximum_von_mises_stress": "von_mises",
            "ks_maximum_principal_stress": "maximum_principal",
            "ks_minimum_principal_stress": "minimum_principal",
        }[stress["type"]]
        if measure != "von_mises":
            command.extend(["--stress-measure", measure])
        if bool(args.gnu_time) != bool(args.gnu_time_log):
            parser.error("--gnu-time and --gnu-time-log must be provided together")
        if args.gnu_time:
            command = [args.gnu_time, "-v", "-o", args.gnu_time_log, *command]
        completed = subprocess.run(command, text=True, capture_output=True)
        if completed.returncode:
            sys.stderr.write(completed.stderr)
            return completed.returncode
        try:
            result = json.loads(completed.stdout)
        except json.JSONDecodeError as error:
            parser.error(f"compiled optimizer returned invalid JSON: {error}")
        history_path = Path(str(prefix) + ".history.csv")
        shutil.copyfile(str(native) + ".history.csv", history_path)
        result["history_csv"] = str(history_path)
        if displacement:
            response_path = Path(str(prefix) + ".response-constraints.csv")
            with history_path.open(newline="", encoding="utf-8") as source, response_path.open(
                    "w", newline="", encoding="utf-8") as destination:
                writer = csv.writer(destination, lineterminator="\n")
                writer.writerow(("iteration", "type", "load_case", "value", "bound", "scale", "normalized_residual"))
                for row in csv.DictReader(source):
                    for constraint in case["constraints"]:
                        kind = constraint["type"]
                        value = float(row["displacement" if kind == "displacement_magnitude" else
                                          "ks_" + {"ks_maximum_von_mises_stress": "von_mises",
                                                   "ks_maximum_principal_stress": "maximum_principal",
                                                   "ks_minimum_principal_stress": "minimum_principal"}[kind] + "_stress"])
                        lower = kind == "ks_minimum_principal_stress"
                        bound = constraint["lower_bound" if lower else "upper_bound"]
                        writer.writerow((row["iteration"], kind, constraint["load_case"], value, bound,
                                         constraint["scale"], (-1 if lower else 1)*(value-bound)/constraint["scale"]))
            result["response_constraints_csv"] = str(response_path)
            result["objective_case"] = case["load"]["objective_case"]
            result["load_resultants"] = {c["name"]: c["resultant"] for c in case["load"]["cases"]}
        if write_density:
            density_path = Path(str(prefix) + ".density.csv")
            shutil.copyfile(str(native) + ".density.csv", density_path)
            result["density_csv"] = str(density_path)
        if solid["enabled"]:
            try:
                report = evaluate(str(native) + ".density.csv", mesh["nx"], mesh["nz"],
                                  solid["threshold"], 1 << solid["solid_refinement_level"],
                                  output_prefix=prefix, stress_specification=stress)
            except (ValueError, RuntimeError, MemoryError) as error:
                parser.error(f"3D L-bracket solid reanalysis failed: {error}")
            fraction = report["solid_volume"] / .128
            report.update(volume_fraction=fraction, target_volume_fraction=opt["volume_fraction"],
                          volume_fraction_residual=fraction-opt["volume_fraction"],
                          volume_feasible=fraction <= opt["volume_fraction"] + 1.e-9)
            solid_path = Path(str(prefix) + ".solid.json")
            solid_path.write_text(json.dumps(report, indent=2, sort_keys=True,
                                             allow_nan=False) + "\n", encoding="utf-8")
            result["solid_reanalysis"] = str(solid_path)
    # The notch is absent from the analysis mesh and the design field.
    volumes = _generated_volumes(case, result["volume_fraction"], .128)
    Path(str(prefix) + ".volumes.json").write_text(
        json.dumps(volumes, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    Path(str(prefix) + ".optimization.json").write_text(
        json.dumps(result, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps(result, sort_keys=True))
    return 0


def _run_gmsh_l_bracket_case(case, args, parser):
    """Run the imported L-bracket API through the normal case-file interface."""
    if args.checkpoint_file or args.resume_from:
        parser.error("Gmsh L-bracket optimization does not yet support checkpoints")
    resolved_case = deepcopy(case)
    resolved_case["backend"] = args.backend or case["backend"]
    if args.no_realization:
        resolved_case["realization"]["enabled"] = False
    executable = Path(args.executable)
    if not executable.is_file():
        parser.error(f"application executable not found: {executable}")
    output_directory = Path(args.output_dir or case["outputs"]["directory"])
    output_directory.mkdir(parents=True, exist_ok=True)
    staged_initial, initial_csv = _stage_initial_design(case, args.case, output_directory)
    if staged_initial is not None:
        resolved_case["optimization"]["initial_design_file"] = staged_initial.name
    resolved_case["outputs"]["directory"] = str(output_directory)
    write_density = (args.density_output or
                     case["outputs"]["density_field"]) != "none"
    output_prefix = output_directory / case["name"]
    body_force_path = None
    if case["load"]["sampled_body_force"] is not None:
        source = (Path(args.case).resolve().parent / case["load"]["sampled_body_force"]).resolve()
        body_force_path = Path(str(output_prefix) + ".body-force.json")
        if source != body_force_path.resolve():
            shutil.copyfile(source, body_force_path)
        resolved_case["load"]["sampled_body_force"] = body_force_path.name
    density_path = Path(str(output_prefix) + ".density.csv")
    history_path = Path(str(output_prefix) + ".history.csv")
    result_path = Path(str(output_prefix) + ".optimization.json")
    resolved_case["outputs"]["density_field"] = (
        density_path.name if write_density else "none"
    )
    resolved_path = Path(str(output_prefix) + ".resolved.json")
    resolved_path.write_text(
        json.dumps(resolved_case, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )

    mesh = case["mesh"]
    optimization = case["optimization"]
    material = case["material"]
    command = [
        str(executable), "--gmsh-elasticity-optimize",
        str((Path(args.case).resolve().parent / mesh["file"]).resolve()),
        "--clamp-boundary-physical-id", str(mesh["gmsh_clamp_boundary_id"]),
        "--load-boundary-physical-id", str(mesh["gmsh_load_boundary_id"]),
        "--vertical-resultant", str(case["load"]["vertical_resultant"]),
        "--young-modulus", str(material["young_modulus"]),
        "--poisson-ratio", str(material["poisson_ratio"]),
        "--kinematics", case["discretization"]["kinematics"],
        "--volume-fraction", str(optimization["volume_fraction"]),
        "--filter-radius", str(optimization["filter_radius"]),
        "--simp-penalty", str(optimization["penalty"]),
        "--minimum-density", str(optimization["minimum_density"]),
        "--minimum-stiffness-ratio",
        str(optimization["minimum_stiffness_ratio"]),
        "--move-limit", str(optimization["move_limit"]),
        "--change-tolerance", str(optimization["change_tolerance"]),
        "--iterations", str(optimization["iterations"]),
        "--backend", resolved_case["backend"],
        "--linear-solver", case["linear_solver"],
        "--solver-tolerance", str(case["solver_options"]["relative_tolerance"]),
        "--solver-max-iterations",
        str(case["solver_options"]["maximum_iterations"]),
    ]
    if optimization.get("stationarity_tolerance") is not None:
        command.extend(["--stationarity-tolerance", str(optimization["stationarity_tolerance"])])
    command.extend(["--operator-representation", case["operator_representation"]])
    scoped_loads = case["load"]["cases"]
    if scoped_loads:
        primary = next(c["resultant"] for c in scoped_loads
                       if c["name"] == case["load"]["objective_case"])
        command.extend(["--gmsh-primary-resultant-x", str(primary[0])])
        displacement = next(c for c in case["constraints"] if c["type"].startswith("displacement_"))
        secondary = next(c["resultant"] for c in scoped_loads if c["name"] == displacement["load_case"])
        point = displacement["point"]
        command.extend(["--gmsh-secondary-resultant-x", str(secondary[0]),
                        "--gmsh-secondary-resultant-y", str(secondary[1]),
                        "--gmsh-displacement-point-x", str(mesh["origin"][0]+point["x"]*mesh["width"]),
                        "--gmsh-displacement-point-y", str(mesh["origin"][1]+point["y"]*mesh["height"]),
                        "--gmsh-displacement-upper-bound", str(displacement["upper_bound"]),
                        "--gmsh-displacement-scale", str(displacement["scale"]),
                        "--gmsh-displacement-mode", displacement["type"].removeprefix("displacement_")])
        if displacement["type"] == "displacement_projection":
            command.extend(["--gmsh-displacement-direction-x", str(displacement["direction"][0]),
                            "--gmsh-displacement-direction-y", str(displacement["direction"][1])])
    if body_force_path is not None:
        command.extend(["--gmsh-body-force-file", str(body_force_path.resolve())])
    role_map = _domain_role_map(case)
    if role_map is not None:
        role_map["default_material"] = material
        role_map["group_roles"] = mesh["gmsh_design_roles"]
        role_map["group_materials"] = mesh["gmsh_elastic_materials"]
        role_map["physical_groups_yx"] = mesh["physical_groups_yx"]
        Path(str(output_prefix)+".domain-regions.json").write_text(
            json.dumps(role_map, indent=2, sort_keys=True)+"\n", encoding="utf-8")
        command.extend(["--gmsh-design-roles-json", json.dumps(mesh["gmsh_design_roles"])])
    if mesh.get("gmsh_elastic_materials"):
        command.extend(["--gmsh-elastic-materials-json",
                        json.dumps(mesh["gmsh_elastic_materials"], separators=(",", ":"))])
    if initial_csv is not None:
        command.extend(["--initial-design-csv", str(initial_csv),
                        "--initial-design-structured-order", "true"])
    if args.raw_design_output:
        command.extend(["--export-raw-design", "true"])
    stress_objective = case["response"]["type"] != "compliance"
    if case["constraints"] or stress_objective:
        stress = (case["response"] if stress_objective else next(
            c for c in case["constraints"] if c["type"].startswith("ks_")))
        command.extend(["--ks-stress-parameter", str(stress["ks_parameter"])])
        if stress_objective:
            command.extend(["--ks-stress-objective", "true"])
        else:
            command.extend([
                ("--ks-stress-lower-bound" if stress["type"] == "ks_minimum_principal_stress"
                 else "--ks-stress-upper-bound"),
                str(stress.get("lower_bound", stress.get("upper_bound"))),
                "--ks-stress-scale", str(stress["scale"]),
            ])
        if stress["type"] in ("ks_maximum_principal_stress", "ks_minimum_principal_stress"):
            command.extend(["--ks-stress-measure",
                "maximum_principal" if stress["type"] == "ks_maximum_principal_stress"
                else "minimum_principal"])
        if stress.get("aggregation"):
            command.extend(["--ks-stress-aggregation", stress["aggregation"]])
        if stress.get("feasible_line_search"):
            command.extend(["--ks-stress-feasible-line-search", "true"])
    if bool(args.gnu_time) != bool(args.gnu_time_log):
        parser.error("--gnu-time and --gnu-time-log must be provided together")
    timed = ([args.gnu_time, "-v", "-o", args.gnu_time_log, *command]
             if args.gnu_time else command)
    completed = subprocess.run(timed, check=False, text=True,
                               capture_output=True)
    if completed.returncode != 0:
        sys.stderr.write(completed.stderr)
        return completed.returncode
    try:
        payload = json.loads(completed.stdout)
    except json.JSONDecodeError as error:
        parser.error(f"compiled optimizer returned invalid JSON: {error}")
    density = payload.pop("final_density_active_cell_order", [])
    centers = payload.pop("final_cell_centers_active_cell_order", [])
    raw_design = payload.pop("final_design_active_cell_order", [])
    if args.raw_design_output:
        if len(raw_design) != len(centers) or len(centers) != case["mesh"]["active_cell_count"]:
            parser.error("compiled optimizer returned an incomplete raw design")
        identity, _, order = structured_design_domain_identity(case, args.case)
        indices = sorted(range(len(centers)),
                         key=lambda i: (round(centers[i][1], 10), round(centers[i][0], 10)))
        if role_map is not None:
            roles = mesh["domain_role_codes_yx"]
            indices = [i for i, (x, y) in zip(indices, mesh["active_cells_xy"])
                       if roles[y*mesh["nx"]+x] == 0]
        document = dict(schema_version=1, dimension=2,
                        effective_subdivisions=case["mesh"]["effective_subdivisions"][:2],
                        design_order=order, design_domain_identity=identity,
                        values=[raw_design[i] for i in indices])
        path = Path(args.raw_design_output)
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps(document, indent=2)+"\n", encoding="utf-8")
    history = payload.pop("history", [])
    if write_density:
        if len(density) != case["mesh"]["active_cell_count"]:
            parser.error(
                "compiled optimizer returned an invalid active-cell density count"
            )
        if len(centers) != len(density):
            parser.error(
                "compiled optimizer did not return a center for each active cell"
            )
        with density_path.open("w", newline="", encoding="utf-8") as stream:
            writer = csv.writer(stream, lineterminator="\n")
            writer.writerow(("active_cell_index", "density"))
            writer.writerows(enumerate(density))
        centers_path = Path(str(output_prefix) + ".cell-centers.csv")
        with centers_path.open("w", newline="", encoding="utf-8") as stream:
            writer = csv.writer(stream, lineterminator="\n")
            writer.writerow(("active_cell_index", "x_center", "y_center"))
            writer.writerows(
                (index, center[0], center[1])
                for index, center in enumerate(centers)
            )
    with history_path.open("w", newline="", encoding="utf-8") as stream:
        fields = [
            "iteration", "compliance", "volume_fraction",
            "max_design_change", "relative_solve_residual"]
        if case["constraints"] or stress_objective:
            kind = (case["response"] if stress_objective else next(
                c for c in case["constraints"] if c["type"].startswith("ks_")))["type"]
            fields.append(kind if kind in ("ks_maximum_principal_stress",
                                           "ks_minimum_principal_stress")
                          else "ks_von_mises_stress")
        if scoped_loads:
            fields.append("displacement")
        writer = csv.DictWriter(stream, fieldnames=fields,
            lineterminator="\n")
        writer.writeheader()
        writer.writerows(history)
    if scoped_loads:
        with Path(str(output_prefix) + ".response-constraints.csv").open("w", newline="", encoding="utf-8") as stream:
            writer = csv.writer(stream, lineterminator="\n")
            writer.writerow(("iteration", "type", "load_case", "value", "upper_bound", "scale", "normalized_residual"))
            for row in history:
                for limit in case["constraints"]:
                    value = row["displacement"] if limit["type"].startswith("displacement_") else row["ks_von_mises_stress"]
                    writer.writerow((row["iteration"], limit["type"], limit["load_case"], value,
                                     limit["upper_bound"], limit["scale"],
                                     (value-limit["upper_bound"])/limit["scale"]))
        payload["objective_case"] = case["load"]["objective_case"]
        payload["load_resultants"] = {c["name"]: c["resultant"] for c in scoped_loads}
    payload["density_order"] = "deal.II active_cell_index" if write_density else None
    fraction = payload["final_active_volume_fraction"]
    volumes = (_regional_volumes(role_map, fraction, optimization["minimum_density"],
                                 case.get("volume_constraints", [])) if role_map else
               _generated_volumes(case, fraction, mesh["active_domain_measure"]))
    if role_map:
        # The removed notch contributes no cells, even in the ersatz solve.
        volumes["outside_domain_ersatz_density_volume"] = 0.
        volumes["design_cells"] = role_map["role_counts"]["design"]
        volumes["volume_fraction"] = fraction
    Path(str(output_prefix) + ".volumes.json").write_text(
        json.dumps(volumes, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    payload["history_csv"] = str(history_path)
    if write_density:
        payload["density_csv"] = str(density_path)
        payload["active_cell_centers_csv"] = str(centers_path)
    if resolved_case["realization"]["enabled"]:
        if (len(density) != case["mesh"]["active_cell_count"] or
                len(centers) != len(density)):
            parser.error(
                "Gmsh L-bracket realization requires active-cell densities "
                "and centers from the compiled optimizer"
            )
        realization_prefix = output_directory / case["name"]
        realized = realize_gmsh_active_density_to_solid(
            case["mesh"], centers, density,
            clamp_group=case["mesh"]["clamp_group"],
            load_group=case["mesh"]["load_group"],
            profile_path=Path(str(realization_prefix) + ".profile.json"),
            stl_path=Path(str(realization_prefix) + ".stl"),
            record_path=Path(str(realization_prefix) + ".realization.json"),
            source_run_id=case["name"],
            units=resolved_case["realization"]["units"],
            threshold=resolved_case["realization"]["threshold"],
            thickness=resolved_case["realization"]["extrusion_thickness"],
        )
        active_field = gmsh_density_grid(
            case["mesh"], centers, density,
            clamp_group=case["mesh"]["clamp_group"],
            load_group=case["mesh"]["load_group"],
        )
        retained_mask_path = Path(
            str(realization_prefix) + ".solid-mask.csv")
        with retained_mask_path.open("w", newline="", encoding="utf-8") as stream:
            writer = csv.writer(stream, lineterminator="\n")
            writer.writerow(("active_cell_index", "retained"))
            writer.writerows(
                (index, realized.profile.mask[y][x])
                for index, (x, y) in enumerate(
                    active_field.active_cell_coordinates)
            )
        solid_command = [
            str(executable), "--gmsh-elasticity-solid-reanalysis",
            str((Path(args.case).resolve().parent / mesh["file"]).resolve()),
            "--retained-cell-mask-csv", str(retained_mask_path),
            "--clamp-boundary-physical-id",
            str(mesh["gmsh_clamp_boundary_id"]),
            "--load-boundary-physical-id",
            str(mesh["gmsh_load_boundary_id"]),
            "--vertical-resultant", str(case["load"]["vertical_resultant"]),
            "--young-modulus", str(material["young_modulus"]),
            "--poisson-ratio", str(material["poisson_ratio"]),
            "--kinematics", case["discretization"]["kinematics"],
            "--operator-representation", case["operator_representation"],
            "--linear-solver", case["linear_solver"],
            "--solver-tolerance",
            str(case["solver_options"]["relative_tolerance"]),
            "--solver-max-iterations",
            str(case["solver_options"]["maximum_iterations"]),
        ]
        if mesh.get("gmsh_elastic_materials"):
            solid_command.extend([
                "--gmsh-elastic-materials-json",
                json.dumps(mesh["gmsh_elastic_materials"], separators=(",", ":")),
            ])
        solid_run = subprocess.run(
            solid_command, check=False, text=True, capture_output=True
        )
        if solid_run.returncode != 0:
            sys.stderr.write(solid_run.stderr)
            return solid_run.returncode
        try:
            solid_result = json.loads(solid_run.stdout)
        except json.JSONDecodeError as error:
            parser.error(f"compiled solid reanalysis returned invalid JSON: {error}")
        solid_result_path = Path(
            str(realization_prefix) + ".solid-reanalysis.json")
        solid_result_path.write_text(
            json.dumps(solid_result, indent=2, sort_keys=True) + "\n",
            encoding="utf-8",
        )
        payload["realization"] = {
            "profile": str(realized.profile_path),
            "stl": str(realized.stl_path),
            "record": str(realized.record_path),
            "retained_cells": realized.profile.retained_cells,
            "area": realized.profile.area,
            "enclosed_volume": realized.record["geometry"]["enclosed_volume"],
            "solid_reanalysis": str(solid_result_path),
        }
        payload["solid_reanalysis"] = solid_result
    result_path.write_text(
        json.dumps(payload, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    print(json.dumps(payload, indent=2, sort_keys=True))
    return 0

def _run_sampled_heat_reference(case, case_path, args, parser):
    """Run a fixed-density sampled-domain heat reference through the app."""
    if args.backend not in (None, "serial"):
        parser.error("sampled_level_set heat reference currently requires the serial backend")
    if args.checkpoint_file or args.resume_from:
        parser.error("sampled_level_set references do not support optimization checkpoints")
    if args.density_output not in (None, "none"):
        parser.error("sampled_level_set references do not write a density field")
    if args.no_realization:
        # This run mode has no design field to realize; accept the shared flag.
        pass
    executable = Path(args.executable)
    if not executable.is_file():
        parser.error(f"application executable not found: {executable}")
    case_path = Path(case_path).resolve()
    resolved_case = deepcopy(case)
    resolved_case["backend"] = "serial"
    output_directory = Path(args.output_dir or case["outputs"]["directory"])
    output_directory.mkdir(parents=True, exist_ok=True)
    resolved_case["outputs"]["directory"] = str(output_directory)

    sample_source = (case_path.parent / case["mesh"]["samples_file"]).resolve()
    if not sample_source.is_file():
        parser.error(f"sampled level-set file not found: {sample_source}")
    sample_copy = output_directory / (case["name"] + ".level-set.csv")
    if sample_source != sample_copy.resolve():
        shutil.copyfile(sample_source, sample_copy)
    resolved_case["mesh"]["samples_file"] = sample_copy.name
    source_samples_file = case["implicit_heat_reference"][
        "source_samples_file"]
    if source_samples_file:
        source_samples_path = (case_path.parent / source_samples_file).resolve()
        if not source_samples_path.is_file():
            parser.error(
                f"sampled heat source file not found: {source_samples_path}")
        source_samples_copy = output_directory / (
            case["name"] + ".source.csv")
        if source_samples_path != source_samples_copy.resolve():
            shutil.copyfile(source_samples_path, source_samples_copy)
        resolved_case["implicit_heat_reference"][
            "source_samples_file"] = source_samples_copy.name
    boundary_samples_files = case["implicit_heat_reference"][
        "dirichlet_box_boundary_samples_files"]
    staged_boundary_samples = {}
    for tag, boundary_samples_file in sorted(boundary_samples_files.items()):
        boundary_source = (case_path.parent / boundary_samples_file).resolve()
        if not boundary_source.is_file():
            parser.error(
                f"sampled heat boundary-temperature file for tag {tag} not found: {boundary_source}")
        boundary_copy = output_directory / (
            case["name"] + f".boundary-tag-{tag}.csv")
        if boundary_source != boundary_copy.resolve():
            shutil.copyfile(boundary_source, boundary_copy)
        staged_boundary_samples[tag] = boundary_copy.name
    resolved_case["implicit_heat_reference"][
        "dirichlet_box_boundary_samples_files"] = staged_boundary_samples
    output_prefix = output_directory / case["name"]
    resolved_path = Path(str(output_prefix) + ".resolved.json")
    resolved_path.write_text(
        json.dumps(resolved_case, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    command = [
        str(executable),
        "--sampled-heat-reference", str(resolved_path),
        "--sampled-level-set", str(sample_copy),
    ]
    if bool(args.gnu_time) != bool(args.gnu_time_log):
        parser.error("--gnu-time and --gnu-time-log must be provided together")
    if args.gnu_time:
        timed_command = [args.gnu_time, "-v", "-o", args.gnu_time_log, *command]
    else:
        timed_command = command
    completed = subprocess.run(timed_command, check=False, text=True,
                               capture_output=True)
    if completed.returncode != 0:
        sys.stderr.write(completed.stderr)
        return completed.returncode
    try:
        payload = json.loads(completed.stdout)
    except json.JSONDecodeError as error:
        parser.error(f"compiled sampled heat reference returned invalid JSON: {error}")
    payload["case"] = case["name"]
    payload["resolved_case"] = str(resolved_path)
    result_path = Path(str(output_prefix) + ".result.json")
    result_path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n",
                           encoding="utf-8")
    print(json.dumps(payload, indent=2, sort_keys=True))
    return 0


def _run_sampled_heat_nested_optimization(case, case_path, args, parser):
    """Run nested NAND/MMA on a sampled cut-heat domain through the app."""
    if args.backend not in (None, "serial"):
        parser.error("nested sampled cut-heat optimization requires the serial backend")
    if args.checkpoint_file or args.resume_from:
        parser.error("nested sampled cut-heat optimization does not support checkpoints")
    if args.kkt_failure_snapshot:
        parser.error("--kkt-failure-snapshot is only supported by elasticity SAND")
    if (args.kkt_snapshot_qp is not None or
            args.kkt_snapshot_min_iterations is not None or args.kkt_snapshot):
        parser.error("KKT snapshot selectors are only supported by elasticity SAND")
    if args.no_realization:
        # The nested cut-cell output has no corresponding structured VTU field.
        pass
    executable = Path(args.executable)
    if not executable.is_file():
        parser.error(f"application executable not found: {executable}")
    case_path = Path(case_path).resolve()
    resolved_case = deepcopy(case)
    resolved_case["backend"] = "serial"
    output_directory = Path(args.output_dir or case["outputs"]["directory"])
    output_directory.mkdir(parents=True, exist_ok=True)
    resolved_case["outputs"]["directory"] = str(output_directory)
    initial_design_source = case["implicit_heat_nested_optimization"][
        "initial_design_file"]
    staged_initial_design = None
    if initial_design_source is not None:
        initial_design_path = (case_path.parent / initial_design_source).resolve()
        if not initial_design_path.is_file():
            parser.error(
                f"nested initial design file not found: {initial_design_path}")
        staged_initial_design = output_directory / (
            case["name"] + ".initial-design-grid.json")
        if initial_design_path != staged_initial_design.resolve():
            shutil.copyfile(initial_design_path, staged_initial_design)
        resolved_case["implicit_heat_nested_optimization"][
            "initial_design_file"] = staged_initial_design.name

    sample_source = (case_path.parent / case["mesh"]["samples_file"]).resolve()
    if not sample_source.is_file():
        parser.error(f"sampled level-set file not found: {sample_source}")
    sample_copy = output_directory / (case["name"] + ".level-set.csv")
    if sample_source != sample_copy.resolve():
        shutil.copyfile(sample_source, sample_copy)
    resolved_case["mesh"]["samples_file"] = sample_copy.name

    reference = resolved_case["implicit_heat_reference"]
    source_file = reference["source_samples_file"]
    if source_file:
        source_path = (case_path.parent / source_file).resolve()
        if not source_path.is_file():
            parser.error(f"sampled heat source file not found: {source_path}")
        source_copy = output_directory / (case["name"] + ".source.csv")
        if source_path != source_copy.resolve():
            shutil.copyfile(source_path, source_copy)
        reference["source_samples_file"] = source_copy.name

    staged_boundary_samples = {}
    for tag, filename in sorted(
            reference["dirichlet_box_boundary_samples_files"].items()):
        source_path = (case_path.parent / filename).resolve()
        if not source_path.is_file():
            parser.error(
                f"sampled heat boundary-temperature file for tag {tag} not found: {source_path}")
        staged_path = output_directory / (
            case["name"] + f".boundary-tag-{tag}.csv")
        if source_path != staged_path.resolve():
            shutil.copyfile(source_path, staged_path)
        staged_boundary_samples[tag] = staged_path.name
    reference["dirichlet_box_boundary_samples_files"] = staged_boundary_samples

    output_prefix = output_directory / case["name"]
    resolved_path = Path(str(output_prefix) + ".resolved.json")
    resolved_path.write_text(
        json.dumps(resolved_case, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    command = [
        str(executable),
        "--sampled-heat-nested-optimization", str(resolved_path),
        "--sampled-level-set", str(sample_copy),
        "--output-prefix", str(output_prefix),
    ]
    if bool(args.gnu_time) != bool(args.gnu_time_log):
        parser.error("--gnu-time and --gnu-time-log must be provided together")
    timed_command = ([args.gnu_time, "-v", "-o", args.gnu_time_log, *command]
                     if args.gnu_time else command)
    completed = subprocess.run(timed_command, check=False, text=True,
                               capture_output=True)
    if completed.returncode != 0:
        sys.stderr.write(completed.stderr)
        return completed.returncode
    try:
        payload = json.loads(completed.stdout)
    except json.JSONDecodeError as error:
        parser.error(
            f"compiled nested sampled heat optimizer returned invalid JSON: {error}")
    for output_key in (
            "optimization_file", "history_file", "design_file",
            "physical_density_file"):
        output_file = payload.get(output_key)
        if not isinstance(output_file, str) or not Path(output_file).is_file():
            parser.error(
                f"compiled nested sampled heat optimizer did not create {output_key}")
    payload["case"] = case["name"]
    payload["resolved_case"] = str(resolved_path)
    result_path = Path(str(output_prefix) + ".result.json")
    result_path.write_text(
        json.dumps(payload, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    print(json.dumps(payload, indent=2, sort_keys=True))
    return 0


def _run_sampled_elasticity_reference(case, case_path, args, parser):
    """Run the bounded fixed-density sampled cut-elasticity reference."""
    if args.backend not in (None, "serial"):
        parser.error("sampled_level_set elasticity reference requires the serial backend")
    if args.checkpoint_file or args.resume_from:
        parser.error("sampled_level_set references do not support optimization checkpoints")
    if args.density_output not in (None, "none"):
        parser.error("sampled_level_set references do not write a density field")
    executable = Path(args.executable)
    if not executable.is_file():
        parser.error(f"application executable not found: {executable}")
    case_path = Path(case_path).resolve()
    resolved_case = deepcopy(case)
    resolved_case["backend"] = "serial"
    output_directory = Path(args.output_dir or case["outputs"]["directory"])
    output_directory.mkdir(parents=True, exist_ok=True)
    resolved_case["outputs"]["directory"] = str(output_directory)
    sample_source = (case_path.parent / case["mesh"]["samples_file"]).resolve()
    sample_copy = output_directory / (case["name"] + ".level-set.csv")
    if not sample_source.is_file():
        parser.error(f"sampled level-set file not found: {sample_source}")
    if sample_source != sample_copy.resolve():
        shutil.copyfile(sample_source, sample_copy)
    resolved_case["mesh"]["samples_file"] = sample_copy.name
    output_prefix = output_directory / case["name"]
    resolved_path = Path(str(output_prefix) + ".resolved.json")
    resolved_path.write_text(json.dumps(resolved_case, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    command = [str(executable), "--sampled-elasticity-reference", str(resolved_path),
               "--sampled-level-set", str(sample_copy)]
    if bool(args.gnu_time) != bool(args.gnu_time_log):
        parser.error("--gnu-time and --gnu-time-log must be provided together")
    timed_command = ([args.gnu_time, "-v", "-o", args.gnu_time_log, *command]
                     if args.gnu_time else command)
    completed = subprocess.run(timed_command, check=False, text=True, capture_output=True)
    if completed.returncode != 0:
        sys.stderr.write(completed.stderr)
        return completed.returncode
    try:
        payload = json.loads(completed.stdout)
    except json.JSONDecodeError as error:
        parser.error(f"compiled sampled elasticity reference returned invalid JSON: {error}")
    payload["case"] = case["name"]
    payload["resolved_case"] = str(resolved_path)
    result_path = Path(str(output_prefix) + ".result.json")
    result_path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps(payload, indent=2, sort_keys=True))
    return 0


def main():
    parser = argparse.ArgumentParser(prog="topd2")
    commands = parser.add_subparsers(dest="command", required=True)
    validate = commands.add_parser("validate", help="validate and resolve a case file")
    validate.add_argument("case")
    validate.add_argument(
        "--explain", action="store_true",
        help="include the selected optimizer capabilities in the report",
    )
    run = commands.add_parser("run", help="run a supported case")
    run.add_argument("case")
    run.add_argument("--executable", help="path to the compiled TO_D2 app")
    run.add_argument("--output-dir", help="override the case output directory")
    run.add_argument("--backend", choices=("serial", "cuda"), help="override case backend")
    run.add_argument("--density-output", choices=("final", "none"),
                     help="override final density-field output selection")
    run.add_argument("--design-output", choices=("final", "none"), default="final",
                     help="write or omit the final heat design field")
    run.add_argument("--raw-design-output", help="save a restartable raw Gmsh L-bracket design")
    run.add_argument("--no-realization", action="store_true",
                     help="skip case-configured geometry export and any supported solid reanalysis")
    run.add_argument("--gnu-time", help="GNU time executable used to measure the app process")
    run.add_argument("--gnu-time-log", help="path for GNU time -v output")
    run.add_argument("--checkpoint-file", help="write a versioned optimization checkpoint")
    run.add_argument("--resume-from", help="resume from a compatible checkpoint")
    run.add_argument("--stop-after-iteration", type=int,
                     help="stop the local heat transfer case at a checkpoint")
    run.add_argument(
        "--kkt-failure-snapshot",
        help="write an exact matrix-free SAND QP snapshot if all GMRES retries fail",
    )
    run.add_argument(
        "--kkt-snapshot-qp", type=int,
        help="capture this one-based matrix-free SAND QP solve before solving it",
    )
    run.add_argument(
        "--kkt-snapshot-min-iterations", type=int,
        help="capture the first completed QP reaching this total GMRES iteration count",
    )
    run.add_argument(
        "--kkt-snapshot",
        help="path for the selected-QP KKT replay snapshot",
    )
    run.add_argument("--checkpoint-every", type=int, default=1,
                     help="write a checkpoint every N completed outer updates")
    realize = commands.add_parser(
        "realize", help="rerun density-to-solid export from an existing VTU field"
    )
    realize.add_argument("case", help="case JSON containing realization settings")
    realize.add_argument("--density-field", required=True,
                         help="saved density VTU to realize")
    realize.add_argument("--output-dir", help="override the case output directory")
    realize.add_argument("--source-run-id",
                         help="provenance ID for the density field (defaults to case name)")
    inspect_mesh = commands.add_parser(
        "inspect-mesh", help="validate and summarize a Gmsh ASCII mesh's physical groups"
    )
    inspect_mesh.add_argument("mesh", help="Gmsh .msh file (ASCII version 2.x or 4.x)")
    inspect_mesh.add_argument("--dimension", type=int, choices=(2, 3),
                              help="require a 2D or 3D domain mesh")
    inspect_mesh.add_argument(
        "--require-group", action="append", default=[], metavar="DIM:NAME",
        help="require a non-empty physical group; may be repeated",
    )
    inspect_mesh.add_argument(
        "--max-file-mib", type=float, default=128.0,
        help="maximum ASCII mesh size read into memory (default: 128 MiB)",
    )
    gmsh_heat = commands.add_parser(
        "gmsh-heat-reference",
        help="run a fixed-density Q1 heat reference on a named-group Gmsh mesh",
    )
    gmsh_heat.add_argument("mesh", help="ASCII Gmsh mesh file")
    gmsh_heat.add_argument("--executable", required=True,
                           help="path to the compiled TO_D2 executable")
    gmsh_heat.add_argument("--dirichlet-group", required=True,
                           help="named 1D physical group held at sink temperature")
    gmsh_heat.add_argument("--source", type=float, default=1.0,
                           help="uniform volumetric heat source")
    gmsh_heat.add_argument("--conductivity", type=float, default=1.0,
                           help="uniform conductivity")
    gmsh_heat.add_argument("--sink-temperature", type=float, default=0.0,
                           help="constant temperature on the selected group")
    gmsh_elasticity = commands.add_parser(
        "gmsh-elasticity-reference",
        help="run a fixed-density Q1 elasticity reference on named Gmsh boundaries",
    )
    gmsh_elasticity.add_argument("mesh", help="ASCII Gmsh mesh file")
    gmsh_elasticity.add_argument("--executable", required=True,
                                  help="path to the compiled TO_D2 executable")
    gmsh_elasticity.add_argument("--clamp-group", required=True,
                                 help="named 1D physical group fixed at zero displacement")
    gmsh_elasticity.add_argument("--load-group", required=True,
                                 help="named 1D physical group receiving vertical traction")
    gmsh_elasticity.add_argument("--traction", type=float, default=-1.0,
                                 help="constant vertical traction (default: -1)")
    gmsh_elasticity.add_argument("--young-modulus", type=float, default=1.0,
                                 help="Young's modulus (default: 1)")
    gmsh_elasticity.add_argument("--poisson-ratio", type=float, default=0.3,
                                 help="Poisson ratio (default: 0.3)")
    gmsh_elasticity.add_argument("--kinematics",
                                 choices=("plane_strain", "plane_stress"),
                                 default="plane_strain",
                                 help="2D constitutive assumption (default: plane_strain)")
    gmsh_elasticity_opt = commands.add_parser(
        "gmsh-elasticity-optimize",
        help="optimize density on a true-notch imported Q1 quadrilateral mesh",
    )
    gmsh_elasticity_opt.add_argument("mesh", help="ASCII Gmsh 2D mesh file")
    gmsh_elasticity_opt.add_argument("--executable", required=True,
                                     help="path to the compiled TO_D2 executable")
    gmsh_elasticity_opt.add_argument("--clamp-group", required=True,
                                     help="named 1D physical group fixed at zero displacement")
    gmsh_elasticity_opt.add_argument("--load-group", required=True,
                                     help="named 1D physical group receiving vertical load")
    gmsh_elasticity_opt.add_argument("--vertical-resultant", type=float,
                                     default=-200e3)
    gmsh_elasticity_opt.add_argument("--young-modulus", type=float, default=70e9)
    gmsh_elasticity_opt.add_argument("--poisson-ratio", type=float, default=0.25)
    gmsh_elasticity_opt.add_argument("--kinematics",
                                     choices=("plane_strain", "plane_stress"),
                                     default="plane_stress")
    gmsh_elasticity_opt.add_argument("--volume-fraction", type=float, default=0.4)
    gmsh_elasticity_opt.add_argument("--filter-radius", type=float, default=0.036)
    gmsh_elasticity_opt.add_argument("--simp-penalty", type=float, default=3.0)
    gmsh_elasticity_opt.add_argument("--minimum-density", type=float, default=1e-3)
    gmsh_elasticity_opt.add_argument("--minimum-stiffness-ratio", type=float,
                                     default=1e-9)
    gmsh_elasticity_opt.add_argument("--move-limit", type=float, default=0.2)
    gmsh_elasticity_opt.add_argument("--iterations", type=int, default=20)
    gmsh_elasticity_opt.add_argument("--backend", choices=("serial", "cuda"),
                                     default="serial")
    gmsh_elasticity_opt.add_argument("--linear-solver",
                                     choices=("SparseDirectUMFPACK", "CG",
                                              "CGJacobi", "CGSSOR", "CGMG"),
                                     default="SparseDirectUMFPACK")
    gmsh_elasticity_opt.add_argument("--output-density", type=Path,
                                     help="write active_cell_index,density CSV")
    args = parser.parse_args()
    if args.command == "inspect-mesh":
        try:
            required_groups = []
            for value in args.require_group:
                dimension_text, separator, name = value.partition(":")
                if not separator or not name or dimension_text not in {"0", "1", "2", "3"}:
                    parser.error("--require-group must use DIM:NAME with DIM in 0..3")
                required_groups.append((int(dimension_text), name))
            if not math.isfinite(args.max_file_mib) or args.max_file_mib <= 0:
                parser.error("--max-file-mib must be a positive finite number")
            print(json.dumps(inspect_gmsh(
                args.mesh, expected_dimension=args.dimension,
                required_groups=tuple(required_groups),
                max_file_bytes=int(args.max_file_mib * 1024 * 1024)),
                indent=2, sort_keys=True))
        except GmshMeshError as error:
            parser.error(str(error))
        return 0
    if args.command == "gmsh-heat-reference":
        if not all(math.isfinite(value) for value in
                   (args.source, args.conductivity, args.sink_temperature)):
            parser.error("source, conductivity, and sink temperature must be finite")
        if args.conductivity <= 0:
            parser.error("conductivity must be positive")
        try:
            mesh = inspect_gmsh(
                args.mesh, expected_dimension=2,
                required_groups=((1, args.dirichlet_group),))
        except GmshMeshError as error:
            parser.error(str(error))
        if len(mesh["domain_groups"]) != 1:
            parser.error(
                "fixed-density heat reference requires exactly one named domain group")
        if not (mesh["gmsh_version"].startswith("2.") or
                mesh["gmsh_version"] in {"4.0", "4.1"}):
            parser.error("deal.II Gmsh stream import requires MSH 2.x, 4.0, or 4.1")
        if mesh["elements_with_multiple_physical_tags"]:
            parser.error("deal.II Gmsh stream import requires one physical tag per element entity")
        supported_types = {"line2", "quadrilateral4"}
        if any(item["type"] not in supported_types
               for item in mesh["element_types"]):
            parser.error(
                "fixed-density heat reference currently requires linear quadrilaterals and boundary lines")
        boundary_groups = [group for group in mesh["physical_groups"]
                           if group["dimension"] == 1]
        if not boundary_groups:
            parser.error("Gmsh mesh has no named physical boundary groups")
        if not any(group["name"] == args.dirichlet_group
                   for group in boundary_groups):
            parser.error("selected Dirichlet group must be a 1D boundary group")
        remapping = []
        selected_tag = next(group["tag"] for group in boundary_groups
                            if group["name"] == args.dirichlet_group)
        for group in boundary_groups:
            remapping.append(
                f"{group['tag']}:{0 if group['tag'] == selected_tag else 1}")
        completed = subprocess.run(
            [args.executable, "--gmsh-heat-reference", args.mesh,
             "--conductivity", str(args.conductivity),
             "--source-strength", str(args.source),
             "--sink-temperature", str(args.sink_temperature),
             "--gmsh-boundary-remapping", ",".join(remapping)],
            check=False, text=True)
        return completed.returncode
    if args.command == "gmsh-elasticity-reference":
        if args.clamp_group == args.load_group:
            parser.error("clamp and load groups must be different")
        if not all(math.isfinite(value) for value in
                   (args.traction, args.young_modulus, args.poisson_ratio)):
            parser.error("traction and material parameters must be finite")
        if args.young_modulus <= 0 or not -1 < args.poisson_ratio < 0.5:
            parser.error("Young's modulus must be positive and Poisson ratio in (-1, 0.5)")
        try:
            mesh = inspect_gmsh(
                args.mesh, expected_dimension=2,
                required_groups=((1, args.clamp_group), (1, args.load_group)))
        except GmshMeshError as error:
            parser.error(str(error))
        if len(mesh["domain_groups"]) != 1:
            parser.error(
                "fixed-density elasticity reference requires exactly one named domain group")
        if not (mesh["gmsh_version"].startswith("2.") or
                mesh["gmsh_version"] in {"4.0", "4.1"}):
            parser.error("deal.II Gmsh stream import requires MSH 2.x, 4.0, or 4.1")
        if mesh["elements_with_multiple_physical_tags"]:
            parser.error("deal.II Gmsh stream import requires one physical tag per element entity")
        if any(item["type"] not in {"line2", "quadrilateral4"}
               for item in mesh["element_types"]):
            parser.error(
                "fixed-density elasticity reference currently requires linear quadrilaterals and boundary lines")
        groups = {group["name"]: group["tag"]
                  for group in mesh["physical_groups"]
                  if group["dimension"] == 1}
        completed = subprocess.run(
            [args.executable, "--gmsh-elasticity-reference", args.mesh,
             "--clamp-boundary-physical-id", str(groups[args.clamp_group]),
             "--load-boundary-physical-id", str(groups[args.load_group]),
             "--young-modulus", str(args.young_modulus),
             "--poisson-ratio", str(args.poisson_ratio),
             "--vertical-traction", str(args.traction),
             "--kinematics", args.kinematics],
            check=False, text=True)
        return completed.returncode
    if args.command == "gmsh-elasticity-optimize":
        if args.clamp_group == args.load_group:
            parser.error("clamp and load groups must be different")
        numeric = (args.vertical_resultant, args.young_modulus,
                   args.poisson_ratio, args.volume_fraction,
                   args.filter_radius, args.simp_penalty,
                   args.minimum_density, args.minimum_stiffness_ratio,
                   args.move_limit)
        if not all(math.isfinite(value) for value in numeric):
            parser.error("all optimization parameters must be finite")
        if args.vertical_resultant == 0 or args.young_modulus <= 0 or not -1 < args.poisson_ratio < 0.5:
            parser.error("resultant must be nonzero; material parameters are invalid")
        if not 0 < args.volume_fraction <= 1 or args.filter_radius < 0 or args.simp_penalty < 1:
            parser.error("volume fraction, filter radius, or SIMP penalty is invalid")
        if args.minimum_stiffness_ratio <= 0 or args.minimum_stiffness_ratio >= 1:
            parser.error("minimum stiffness ratio must be in (0, 1)")
        if not 0 <= args.minimum_density < args.volume_fraction:
            parser.error("minimum density must be in [0, volume fraction)")
        if not 0 < args.move_limit <= 1 or args.iterations < 0:
            parser.error("move limit or iteration count is invalid")
        try:
            mesh = inspect_gmsh(
                args.mesh, expected_dimension=2,
                required_groups=((1, args.clamp_group), (1, args.load_group)))
        except GmshMeshError as error:
            parser.error(str(error))
        if not (mesh["gmsh_version"].startswith("2.") or
                mesh["gmsh_version"] in {"4.0", "4.1"}):
            parser.error("deal.II Gmsh stream import requires MSH 2.x, 4.0, or 4.1")
        if mesh["elements_with_multiple_physical_tags"] or len(mesh["domain_groups"]) != 1:
            parser.error("optimization requires one domain group and one physical tag per element")
        if any(item["type"] not in {"line2", "quadrilateral4"}
               for item in mesh["element_types"]):
            parser.error("optimization requires linear quadrilaterals and boundary lines")
        groups = {group["name"]: group["tag"]
                  for group in mesh["physical_groups"]
                  if group["dimension"] == 1}
        command = [
            args.executable, "--gmsh-elasticity-optimize", args.mesh,
            "--clamp-boundary-physical-id", str(groups[args.clamp_group]),
            "--load-boundary-physical-id", str(groups[args.load_group]),
            "--vertical-resultant", str(args.vertical_resultant),
            "--young-modulus", str(args.young_modulus),
            "--poisson-ratio", str(args.poisson_ratio),
            "--kinematics", args.kinematics,
            "--volume-fraction", str(args.volume_fraction),
            "--filter-radius", str(args.filter_radius),
            "--simp-penalty", str(args.simp_penalty),
            "--minimum-density", str(args.minimum_density),
            "--minimum-stiffness-ratio", str(args.minimum_stiffness_ratio),
            "--move-limit", str(args.move_limit),
            "--iterations", str(args.iterations),
            "--backend", args.backend,
            "--linear-solver", args.linear_solver,
        ]
        completed = subprocess.run(command, check=False, text=True,
                                   capture_output=True)
        if completed.returncode != 0:
            sys.stderr.write(completed.stderr)
            return completed.returncode
        try:
            payload = json.loads(completed.stdout)
        except json.JSONDecodeError as error:
            parser.error(f"compiled optimizer returned invalid JSON: {error}")
        density = payload.pop("final_density_active_cell_order", [])
        if args.output_density:
            args.output_density.parent.mkdir(parents=True, exist_ok=True)
            with args.output_density.open("w", newline="", encoding="utf-8") as stream:
                writer = csv.writer(stream)
                writer.writerow(("active_cell_index", "density"))
                writer.writerows(enumerate(density))
            payload["density_csv"] = str(args.output_density)
        print(json.dumps(payload, indent=2, sort_keys=True))
        return 0
    try:
        raw_case = json.loads(Path(args.case).read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        raw_case = {}
    if isinstance(raw_case, dict) and raw_case.get("benchmark") in (
            "elasticity_trust_region_pilot", "heat_trust_region_pilot"):
        try:
            from trust_region_case import load_pilot, run_pilot
            pilot = load_pilot(args.case)
            if args.command == "validate":
                if args.explain:
                    pilot = dict(pilot, capabilities={"backend": "serial", "maximum_cells": 128,
                        "optimizers": ["SLSQP", "TRUST_CONSTR"], "responses": ["thermal_compliance" if pilot["physics"] == "heat" else "compliance", "volume"]})
                print(json.dumps(pilot, indent=2, sort_keys=True))
                return 0
            if args.command != "run":
                parser.error("the trust-region pilot supports validate and run only")
            return run_pilot(pilot, args)
        except (ImportError, OSError, ValueError, KeyError, TypeError) as error:
            parser.error(str(error))
    if isinstance(raw_case, dict) and raw_case.get("benchmark") == "elasticity_ab_supports_pilot":
        try:
            from ab_supports_case import load_pilot, run_pilot
            pilot = load_pilot(args.case)
            if args.command == "validate":
                if args.explain:
                    pilot = dict(pilot, capabilities={"backend": "serial", "maximum_cells": 128,
                        "responses": ["compliance", "ks_von_mises", "displacement_magnitude"]})
                print(json.dumps(pilot, indent=2, sort_keys=True))
                return 0
            if args.command != "run":
                parser.error("the A/B Q1 pilot supports validate and run only")
            return run_pilot(pilot, args)
        except (ImportError, OSError, ValueError, KeyError, TypeError) as error:
            parser.error(str(error))
    if args.command == "run" and not args.executable:
        parser.error("run requires --executable for native cases")
    try:
        case = load_case(args.case)
    except CaseConfigError as error:
        parser.error(str(error))
    if case["benchmark"] in ("local_heat_transfer", "local_elasticity_transfer", "local_heat_transfer_3d", "local_elasticity_transfer_3d"):
        if args.command == "validate":
            print(json.dumps(case, indent=2, sort_keys=True))
            return 0
        if args.command == "run":
            from local_transfer_case import run_local_transfer_case
            try:
                return run_local_transfer_case(case, args)
            except (ValueError, OSError, KeyError, json.JSONDecodeError) as error:
                parser.error(str(error))
        parser.error("local transfer supports validate and run")
    if args.command == "run" and args.stop_after_iteration is not None:
        parser.error("--stop-after-iteration is supported only for local transfer")
    if args.command == "validate":
        if args.explain:
            capabilities = optimizer_capabilities(case["optimizer"])
            from case_explanation import explain_model
            report = {
                "case": case,
                "model": explain_model(case),
                "optimizer_capabilities": {
                    "name": case["optimizer"],
                    "selected_formulation": case["formulation"],
                    "selected_design_variables": (
                        "binary_design" if capabilities["supports_binary_design"]
                        and "continuous_density" not in capabilities["design_variables"]
                        else "continuous_density"
                    ),
                    "requires_objective_gradient": capabilities[
                        "requires_objective_gradient"
                    ],
                    "supports_binary_design": capabilities[
                        "supports_binary_design"
                    ],
                    "maximum_inequality_constraints": capabilities[
                        "maximum_inequality_constraints"
                    ],
                    "inequality_constraint_kinds": sorted(
                        capabilities["constraint_kinds"]
                    ),
                    "equality_constraints": capabilities[
                        "equality_constraints"
                    ],
                    "requires_hessian": capabilities["requires_hessian"],
                    "requires_constraint_gradients": capabilities["requires_constraint_gradients"],
                    "design_bounds": capabilities["design_bounds"],
                    "subproblem_solver": capabilities["subproblem_solver"],
                    "supported_formulations": sorted(
                        capabilities["formulations"]
                    ),
                    "domain_restrictions": (
                        None if not capabilities["supported_physics"] else {
                            "physics": sorted(capabilities["supported_physics"]),
                            "dimensions": sorted(capabilities["dimensions"]),
                            "benchmarks": sorted(capabilities["benchmarks"]),
                        }
                    ),
                },
            }
            print(json.dumps(report, indent=2, sort_keys=True))
        else:
            print(json.dumps(case, indent=2, sort_keys=True))
        return 0

    if args.command == "realize":
        if not case["realization"]["enabled"]:
            parser.error("realize requires realization.enabled=true in the case")
        density_field = Path(args.density_field)
        if not density_field.is_file():
            parser.error(f"density field not found: {density_field}")
        output_directory = Path(args.output_dir or case["outputs"]["directory"])
        output_directory.mkdir(parents=True, exist_ok=True)
        output_prefix = output_directory / case["name"]
        try:
            _realize_density_field(
                case, density_field, output_prefix, args.source_run_id
            )
        except (OSError, ValueError, RuntimeError) as error:
            parser.error(f"realization failed: {error}")
        print(f"Realization exported from {density_field} to {output_prefix}")
        return 0

    if args.command == "run" and case["mesh"]["type"] == "sampled_level_set":
        if case["physics"] == "heat":
            if case["run_mode"] == "nested_density_optimization":
                return _run_sampled_heat_nested_optimization(
                    case, args.case, args, parser)
            return _run_sampled_heat_reference(case, args.case, args, parser)
        return _run_sampled_elasticity_reference(case, args.case, args, parser)

    if (args.command == "run" and
            case["benchmark"] == "l_bracket_stress_3d_pilot"):
        return _run_l_bracket_stress_3d_pilot(case, args, parser)

    if (args.command == "run" and args.raw_design_output and not
            (case["mesh"]["type"] == "gmsh" and case["benchmark"] == "l_bracket" and
             case["physics"] == "elasticity")):
        parser.error("--raw-design-output requires a Gmsh L-bracket optimization")
    if (args.command == "run" and case["mesh"]["type"] == "gmsh" and
            case["physics"] == "elasticity" and
            case["benchmark"] == "l_bracket"):
        return _run_gmsh_l_bracket_case(case, args, parser)

    resolved_case = deepcopy(case)
    resolved_case["backend"] = args.backend or case["backend"]
    if (resolved_case["operator_representation"] == "matrix_free_cpu" and
            resolved_case["backend"] != "serial"):
        parser.error("matrix_free_cpu requires the serial backend")

    executable = Path(args.executable)
    if not executable.is_file():
        parser.error(f"application executable not found: {executable}")
    output_directory = Path(args.output_dir or case["outputs"]["directory"])
    output_directory.mkdir(parents=True, exist_ok=True)
    resolved_case["outputs"]["density_field"] = (
        args.density_output or case["outputs"]["density_field"]
    )
    if args.no_realization:
        resolved_case["realization"]["enabled"] = False
    realize_in_memory = (
        resolved_case["outputs"]["density_field"] == "none" and
        resolved_case["realization"]["enabled"]
    )
    resolved_case["outputs"]["directory"] = str(output_directory)
    output_prefix = output_directory / case["name"]
    staged_initial_design_path, initial_design_values_path = _stage_initial_design(
        case, args.case, output_directory)
    if staged_initial_design_path is not None:
        resolved_case["optimization"]["initial_design_file"] = (
            staged_initial_design_path.name
        )
    sampled_source_path = None
    sampled_source_copy_path = None
    body_force_grid = None
    if case["load"]["sampled_body_force"] is not None:
        if args.checkpoint_file or args.resume_from:
            parser.error("sampled body force does not support checkpoints")
        body_force_grid = load_body_force_grid(
            case["load"]["sampled_body_force"], args.case, case["mesh"])
        source = (Path(args.case).resolve().parent / case["load"]["sampled_body_force"]).resolve()
        copy_path = output_directory / (case["name"] + ".body-force.json")
        if source != copy_path.resolve():
            shutil.copyfile(source, copy_path)
        resolved_case["load"]["sampled_body_force"] = copy_path.name
    sampled_load_case_paths = {}
    if case["load"]["sampled_source"] is not None:
        sampled_source_path = (
            Path(args.case).resolve().parent / case["load"]["sampled_source"]
        ).resolve()
        sampled_source_copy_path = output_directory / (
            case["name"] + ".sampled-source.csv"
        )
        if sampled_source_path != sampled_source_copy_path.resolve():
            shutil.copyfile(sampled_source_path, sampled_source_copy_path)
        resolved_case["load"]["sampled_source"] = sampled_source_copy_path.name
    for load_case_item in resolved_case["load"]["cases"]:
        sampled_source = load_case_item.get("sampled_source")
        if sampled_source is None:
            continue
        source_path = (Path(args.case).resolve().parent / sampled_source).resolve()
        copy_path = output_directory / (
            case["name"] + "." + load_case_item["name"] + ".sampled-source.csv"
        )
        if source_path != copy_path.resolve():
            shutil.copyfile(source_path, copy_path)
        load_case_item["sampled_source"] = copy_path.name
        sampled_load_case_paths[load_case_item["name"]] = str(copy_path.resolve())

    checkpoint_requested = bool(args.checkpoint_file or args.resume_from)
    checkpoint_identity = None
    if checkpoint_requested:
        opt = resolved_case["optimization"]
        supported = (
            resolved_case["physics"] == "elasticity" and
            resolved_case["benchmark"] == "cantilever" and
            resolved_case["dimension"] == 2 and
            resolved_case["optimizer"] == "MMA" and
            opt["material_interpolation"] == "RAMP" and
            opt["regularization_type"] == "none" and
            len(resolved_case["load"]["cases"]) <= 1
        )
        if not supported:
            parser.error(
                "checkpoints currently support 2D single-load elasticity "
                "cantilever MMA/RAMP cases without regularization"
            )
        if args.checkpoint_every < 1:
            parser.error("--checkpoint-every must be a positive integer")
        if args.resume_from and not Path(args.resume_from).is_file():
            parser.error(f"restart checkpoint not found: {args.resume_from}")
        identity_case = deepcopy(resolved_case)
        identity_case.pop("name", None)
        identity_case.pop("outputs", None)
        identity_case["optimization"].pop("iterations", None)
        identity_bytes = json.dumps(
            identity_case, sort_keys=True, separators=(",", ":"),
            ensure_ascii=True,
        ).encode("utf-8")
        checkpoint_identity = hashlib.sha256(identity_bytes).hexdigest()
        if not args.checkpoint_file:
            args.checkpoint_file = args.resume_from
        resolved_case["checkpoint"] = {
            "schema_version": 1,
            "enabled": True,
            "identity": checkpoint_identity,
            "every_updates": args.checkpoint_every,
            "resumed": bool(args.resume_from),
        }

    resolved_path = Path(str(output_prefix) + ".resolved.json")
    resolved_path.write_text(
        json.dumps(resolved_case, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    role_map = _domain_role_map(resolved_case)
    if role_map is not None:
        if case["material_table"]:
            role_map["material_table"] = case["material_table"]
            role_map["default_material"] = case["material"]
            role_map["region_materials"] = {
                region["name"]: region.get("material", "default")
                for region in case["domain_regions"]
            }
        Path(str(output_prefix) + ".domain-regions.json").write_text(
            json.dumps(role_map, indent=2, sort_keys=True) + "\n",
            encoding="utf-8",
        )
    command = [
        str(executable),
        "--physics", case["physics"],
        "--benchmark", case["benchmark"],
        "--dimension", str(case["dimension"]),
        "--fe-degree", str(case["discretization"]["polynomial_degree"]),
        "--nx", str(case["mesh"]["effective_subdivisions"][0]),
        "--ny", str(case["mesh"]["effective_subdivisions"][1]),
        "--width", str(case["mesh"]["width"]),
        "--height", str(case["mesh"]["height"]),
        "--volume-fraction", str(case["optimization"]["volume_fraction"]),
        "--iterations", str(case["optimization"]["iterations"]),
        "--filter-radius", str(case["optimization"]["filter_radius"]),
        "--design-filter", case["optimization"]["design_filter"],
        "--filter-storage", case["optimization"]["filter_storage"],
        "--projection-threshold",
        str(case["optimization"]["projection_threshold"]),
        "--projection-mode", case["optimization"]["projection_mode"],
        "--projection-threshold-offset",
        str(case["optimization"]["projection_threshold_offset"]),
        "--projection-beta", str(case["optimization"]["projection_beta"]),
        "--projection-beta-final",
        str(case["optimization"]["projection_beta_final"]),
        "--projection-beta-continuation-iterations",
        str(case["optimization"]["projection_beta_continuation_iterations"]),
        "--regularization-type",
        case["optimization"]["regularization_type"],
        "--regularization-weight",
        str(case["optimization"]["regularization_weight"]),
        "--regularization-weight-final",
        str(case["optimization"]["regularization_weight_final"]),
        "--regularization-continuation-iterations",
        str(case["optimization"]["regularization_continuation_iterations"]),
        "--regularization-length-scale",
        str(case["optimization"]["regularization_length_scale"]),
        "--move-limit", str(case["optimization"]["move_limit"]),
        "--penalty", str(case["optimization"]["penalty"]),
        "--penalty-final", str(case["optimization"]["penalty_final"]),
        "--penalty-continuation-iterations",
        str(case["optimization"]["penalty_continuation_iterations"]),
        "--material-interpolation",
        case["optimization"]["material_interpolation"],
        "--ramp-parameter", str(case["optimization"]["ramp_parameter"]),
        "--ramp-parameter-final",
        str(case["optimization"]["ramp_parameter_final"]),
        "--ramp-parameter-continuation-iterations",
        str(case["optimization"]["ramp_parameter_continuation_iterations"]),
        "--minimum-density", str(case["optimization"]["minimum_density"]),
        "--minimum-stiffness-ratio",
        str(case["optimization"]["minimum_stiffness_ratio"]),
        "--minimum-conductivity-ratio",
        str(case["optimization"]["minimum_conductivity_ratio"]),
        "--change-tolerance", str(case["optimization"]["change_tolerance"]),
        "--beso-rate-decay-iterations",
        str(case["optimization"]["beso_rate_decay_iterations"]),
        "--beso-final-evolutionary-rate",
        str(case["optimization"]["beso_final_evolutionary_rate"]),
        "--beso-stability-window",
        str(case["optimization"]["beso_stability_window"]),
        "--beso-volume-evolution-rate",
        str(case["optimization"]["beso_volume_evolution_rate"]),
        "--beso-maximum-addition-ratio",
        str(case["optimization"]["beso_maximum_addition_ratio"]),
        "--beso-swap-budget-ratio",
        str(case["optimization"]["beso_swap_budget_ratio"]),
        "--beso-swap-tabu-updates",
        str(case["optimization"]["beso_swap_tabu_updates"]),
        "--beso-maximum-member-width-cells",
        str(case["optimization"]["beso_maximum_member_width_cells"]),
        "--beso-maximum-member-width-penalty",
        str(case["optimization"]["beso_maximum_member_width_penalty"]),
        "--beso-local-volume-radius-cells",
        str(case["optimization"]["beso_local_volume_radius_cells"]),
        "--beso-local-volume-max-fraction",
        str(case["optimization"]["beso_local_volume_max_fraction"]),
        "--beso-local-volume-dual-step",
        str(case["optimization"]["beso_local_volume_dual_step"]),
        "--beso-local-volume-multiplier-cap",
        str(case["optimization"]["beso_local_volume_multiplier_cap"]),
        "--beso-local-volume-ks-tolerance",
        str(case["optimization"]["beso_local_volume_ks_tolerance"]),
        "--beso-candidate-reanalysis-count",
        str(case["optimization"]["beso_candidate_reanalysis_count"]),
        "--beso-candidate-reanalysis-state-count",
        str(case["optimization"]["beso_candidate_reanalysis_state_count"]),
        "--beso-candidate-reanalysis-state-interval",
        str(case["optimization"]["beso_candidate_reanalysis_state_interval"]),
        "--beso-candidate-reanalysis-cg-iterations",
        str(case["optimization"]["beso_candidate_reanalysis_cg_iterations"]),
        "--beso-initialization",
        case["optimization"]["beso_initialization"],
        "--beso-initial-seed",
        str(case["optimization"]["beso_initial_seed"]),
        "--linear-solver", case["linear_solver"],
        "--preconditioner", case["preconditioner"],
        "--optimizer", case["optimizer"],
        "--formulation", case["formulation"],
        "--operator-representation", case["operator_representation"],
        "--solver-tolerance", str(case["solver_options"]["relative_tolerance"]),
        "--solver-max-iterations",
        str(case["solver_options"]["maximum_iterations"]),
        "--backend", resolved_case["backend"],
        "--density-output", resolved_case["outputs"]["density_field"],
        "--design-output", args.design_output,
        "--report-maximum-von-mises-stress",
        str(resolved_case["outputs"][
            "report_maximum_von_mises_stress"
        ]).lower(),
        "--output-prefix", str(output_prefix),
    ]
    if case["optimization"].get("oc_line_search", False):
        command.extend(["--oc-line-search", "true"])
    if case["optimization"].get("mma_scaled_regularization", False):
        command.extend(["--mma-scaled-regularization", "true"])
    if case["optimization"].get("mma_line_search", False):
        command.extend(["--mma-line-search", "true"])
    if case["optimization"].get("spectral_quasi_newton", False):
        command.extend(["--spectral-quasi-newton", "true"])
    if case["optimization"].get("spectral_density_metric", False):
        command.extend(["--spectral-density-metric", "true"])
    if case["optimization"].get("spectral_gradient", False):
        command.extend(["--spectral-gradient", "true"])
    projection_field = resolved_case["outputs"]["projection_field"]
    if projection_field and projection_field != "intermediate":
        command.extend(["--projection-output-field", projection_field])
    if realize_in_memory:
        command.extend(["--density-memory", "true"])
    if checkpoint_requested:
        command.extend([
            "--checkpoint-file", str(args.checkpoint_file),
            "--checkpoint-identity", checkpoint_identity,
            "--checkpoint-every", str(args.checkpoint_every),
        ])
        if args.resume_from:
            command.extend(["--resume-from", str(args.resume_from)])
    if args.kkt_failure_snapshot:
        if not (case["physics"] == "elasticity" and
                case["formulation"] == "SAND" and
                case["optimizer"] == "SAND_SQP"):
            parser.error(
                "--kkt-failure-snapshot requires an elasticity SAND_SQP case"
            )
        command.extend([
            "--kkt-failure-snapshot", str(args.kkt_failure_snapshot)
        ])
    selectors = [("--kkt-snapshot-qp", args.kkt_snapshot_qp),
                 ("--kkt-snapshot-min-iterations", args.kkt_snapshot_min_iterations)]
    selected = [(name, value) for name, value in selectors if value is not None]
    if len(selected) != (1 if args.kkt_snapshot is not None else 0):
        parser.error("--kkt-snapshot requires exactly one QP selector")
    if selected:
        selector, value = selected[0]
        if value <= 0:
            parser.error(f"{selector} must be a positive integer")
        if (args.kkt_failure_snapshot and
                Path(args.kkt_failure_snapshot).resolve() == Path(args.kkt_snapshot).resolve()):
            parser.error("failure and selected snapshot paths must differ")
        if not (case["physics"] == "elasticity" and
                case["formulation"] == "SAND" and
                case["optimizer"] == "SAND_SQP"):
            parser.error("KKT snapshot selectors require an elasticity SAND_SQP case")
        command.extend([
            selector, str(value),
            "--kkt-snapshot", str(args.kkt_snapshot),
        ])
    if initial_design_values_path is not None:
        command.extend(["--initial-design-csv", str(initial_design_values_path)])
    if case["run_mode"] == "fixed_density_reference":
        command.extend(["--fixed-density-reference", "true"])
    if case["mesh"]["type"] == "gmsh":
        command.extend([
            "--gmsh-heat-optimization",
            str((Path(args.case).resolve().parent / case["mesh"]["file"]).resolve()),
            "--gmsh-boundary-remapping",
            ",".join(f"{physical}:{canonical}"
                     for physical, canonical in case["mesh"]["gmsh_boundary_remapping"]),
            "--heat-cell-roles-json",
            json.dumps(case["mesh"]["domain_role_codes_yx"], separators=(",", ":")),
        ])
        material_regions = case["mesh"].get("gmsh_material_regions", [])
        if material_regions:
            material_case = dict(case, domain_regions=material_regions)
            command.extend([
                "--domain-regions-json",
                json.dumps(_material_regions(material_case), separators=(",", ":")),
            ])
        if case["mesh"].get("gmsh_boundary_fluxes"):
            command.extend([
                "--gmsh-heat-boundary-fluxes",
                ",".join(
                    f"{boundary_id}:{flux}"
                    for boundary_id, flux in case["mesh"][
                        "gmsh_boundary_fluxes"]
                ),
            ])
    elif case["domain_regions"]:
        command.extend([
            "--domain-regions-json",
            json.dumps(_material_regions(case) if case["material_table"] else
                       case["domain_regions"], separators=(",", ":")),
        ])
    if case["dimension"] == 2:
        origin_x, origin_y = case["mesh"]["origin"]
        command.extend(["--origin-x", str(origin_x),
                        "--origin-y", str(origin_y)])
    if case["dimension"] == 3:
        command.extend(["--nz", str(case["mesh"]["effective_subdivisions"][2]),
                        "--depth", str(case["mesh"]["depth"])])
        if any(case["mesh"]["origin"]):
            for axis, value in zip("xyz", case["mesh"]["origin"]):
                command.extend([f"--origin-{axis}", str(value)])
    if case["physics"] == "elasticity":
        command.extend(["--response-type", case["response"]["type"],
                        "--young-modulus", str(case["material"]["young_modulus"]),
                        "--poisson-ratio", str(case["material"]["poisson_ratio"])])
        if case["response"]["type"] == "displacement_projection":
            command.extend([
                "--elasticity-displacement-objective-json",
                json.dumps(case["response"]["projection"], separators=(",", ":")),
            ])
        elif case["response"]["type"] == "displacement_magnitude":
            command.extend([
                "--elasticity-displacement-objective-json",
                json.dumps({**case["response"]["magnitude"], "type": "displacement_magnitude"},
                           separators=(",", ":")),
            ])
        if case["constraints"]:
            command.extend([
                "--elasticity-constraints-json",
                json.dumps(case["constraints"], separators=(",", ":")),
            ])
        elif "displacement_constraint_3d" in case:
            command.extend([
                "--elasticity-constraints-json",
                json.dumps([case["displacement_constraint_3d"]] +
                           ([case["stress_constraint_3d"]] if "stress_constraint_3d" in case else []),
                           separators=(",", ":")),
            ])
        if case["benchmark"] == "cantilever":
            patch = case["load"]["patch"]
            command.extend([
                "--load-patch-y-center", str(patch["center_y"]),
                "--load-patch-y-width", str(patch["width_y"]),
            ])
            if case["dimension"] == 3:
                command.extend([
                    "--load-patch-z-center", str(patch["center_z"]),
                    "--load-patch-z-width", str(patch["width_z"]),
                ])
            if body_force_grid is not None:
                cli_load_cases = [dict(
                    name="default", weight=1.0,
                    vertical_traction=case["load"]["vertical_traction"],
                    patch=patch, body_force_file=str(copy_path.resolve()))]
                command.extend([
                    "--elasticity-load-cases-json",
                    json.dumps(cli_load_cases, separators=(",", ":")),
                ])
            elif case["load"]["cases"]:
                loads = case["load"]["cases"]
                # The native JSON interface requires normalized weights. Named-only
                # responses never use these compatibility values in an aggregate.
                if all("weight" not in load for load in loads):
                    loads = [dict(load, weight=1.0 / len(loads)) for load in loads]
                command.extend([
                    "--elasticity-load-cases-json",
                    json.dumps(loads, separators=(",", ":")),
                    "--elasticity-case-aggregation", case["load"]["aggregation"],
                ])
                if case["load"].get("objective_case"):
                    command.extend(["--elasticity-objective-case", case["load"]["objective_case"]])
        if case["benchmark"] in {"mbb_half", "mbb_full"}:
            command.extend(["--point-force", str(case["load"]["point_force"])])
        else:
            command.extend(
                ["--vertical-traction", str(case["load"]["vertical_traction"])]
            )
    else:
        command.extend(
            [
                "--response-type", case["response"]["type"],
                "--thermal-conductivity",
                str(case["material"]["thermal_conductivity"]),
                "--heat-source", str(case["load"]["heat_source"]),
                "--heat-source-regions-json",
                json.dumps(case["load"]["source_regions"], separators=(",", ":")),
            ]
        )
        if case["load"].get("design_dependent_source"):
            command.extend(["--design-dependent-heat-source", "true"])
        if case["load"]["boundary_fluxes"]:
            ids = {"x_max": 1, "y_min": 2, "y_max": 3, "z_min": 4, "z_max": 5}
            command.extend([
                "--generated-heat-boundary-fluxes",
                ",".join(f"{ids[face]}:{flux}" for face, flux in
                         sorted(case["load"]["boundary_fluxes"].items())),
            ])
        if sampled_source_path is not None:
            command.extend([
                "--heat-source-samples-csv", str(sampled_source_copy_path)
            ])
        if case["constraints"]:
            command.extend([
                "--heat-constraints-json",
                json.dumps(case["constraints"], separators=(",", ":")),
            ])
        if case["load"]["cases"]:
            cli_load_cases = deepcopy(case["load"]["cases"])
            for load_case_item in cli_load_cases:
                if load_case_item["name"] in sampled_load_case_paths:
                    load_case_item["sampled_source"] = sampled_load_case_paths[
                        load_case_item["name"]
                    ]
            command.extend([
                "--heat-load-cases-json",
                json.dumps(cli_load_cases, separators=(",", ":")),
                "--heat-case-aggregation",
                case["load"]["aggregation"],
            ])
        if case["dimension"] == 2:
            sinks = case["load"]["sinks"]
            if sinks:
                command.extend([
                    "--heat-sink-y-patches-json",
                    json.dumps(sinks, separators=(",", ":")),
                ])
            else:
                sink = case["load"]["sink"]
                command.extend([
                    "--heat-sink-y-center", str(sink["center_y"]),
                    "--heat-sink-y-width", str(sink["width_y"]),
                ])
        else:
            ranges = case["load"]["sink_patch_3d"]["ranges"]
            command.extend([
                "--heat-sink-y-min", str(ranges["y"][0]),
                "--heat-sink-y-max", str(ranges["y"][1]),
                "--heat-sink-z-min", str(ranges["z"][0]),
                "--heat-sink-z-max", str(ranges["z"][1]),
            ])
        if case["response"]["type"] in ("mean_temperature", "ks_maximum_temperature"):
            region = case["response"]["region"]
            if case["response"]["type"] == "ks_maximum_temperature":
                command.extend(["--response-ks-parameter",
                                str(case["response"]["ks_parameter"])])
            command.extend(
                [
                    "--response-region-name", region["name"],
                    "--response-x-min", str(region["x_min"]),
                    "--response-x-max", str(region["x_max"]),
                    "--response-y-min", str(region["y_min"]),
                    "--response-y-max", str(region["y_max"]),
                ]
            )
            if case["dimension"] == 3:
                command.extend(
                    ["--response-z-min", str(region["z_min"]),
                     "--response-z-max", str(region["z_max"])]
                )
    if bool(args.gnu_time) != bool(args.gnu_time_log):
        parser.error("--gnu-time and --gnu-time-log must be provided together")
    timed_command = ([args.gnu_time, "-v", "-o", args.gnu_time_log, *command]
                     if args.gnu_time else command)
    memory_grid = None
    if realize_in_memory:
        application_result = subprocess.run(
            timed_command, check=False, text=True, stdout=subprocess.PIPE)
        marker = "TO_D2_DENSITY_JSON "
        density_lines = []
        for line in application_result.stdout.splitlines():
            if line.startswith(marker):
                density_lines.append(line[len(marker):])
            else:
                print(line)
        if application_result.returncode == 0:
            if len(density_lines) != 1:
                parser.error("compiled optimizer did not return one physical density field")
            try:
                memory_grid = _density_grid_from_memory(
                    case, json.loads(density_lines[0]))
            except (ValueError, TypeError) as error:
                parser.error(f"invalid in-memory density field: {error}")
    else:
        application_result = subprocess.run(timed_command, check=False)
    summary_path = Path(str(output_prefix) + ".optimization.json")
    if application_result.returncode == 0 and summary_path.is_file():
        summary = json.loads(summary_path.read_text(encoding="utf-8"))
        volumes = None
        if role_map is not None:
            volumes = _regional_volumes(
                role_map, summary["volume_fraction"], case["optimization"]["minimum_density"],
                case.get("volume_constraints", []))
        elif case["mesh"]["type"] in ("generated_rectangle", "generated_box"):
            volumes = _generated_volumes(case, summary["volume_fraction"])
        if volumes is not None:
            if projection_field:
                volumes["projection_field"] = "dilated"
            Path(str(output_prefix) + ".volumes.json").write_text(
                json.dumps(volumes, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    design_csv_path = Path(str(output_prefix) + ".design.csv")
    if (application_result.returncode == 0 and args.design_output == "final" and
            design_csv_path.is_file()):
        with design_csv_path.open(newline="", encoding="utf-8") as stream:
            rows = list(csv.DictReader(stream))
        design_values = []
        for index, row in enumerate(rows):
            if int(row["active_design_index"]) != index:
                parser.error("compiled optimizer returned a noncontiguous design order")
            design_values.append(float(row["design_value"]))
        identity, design_count, design_order = heat_design_domain_identity(
            case, Path(args.case).resolve())
        if len(design_values) != design_count:
            parser.error("compiled optimizer returned an invalid heat design count")
        design_document = {
            "schema_version": 1,
            "dimension": case["dimension"],
            "effective_subdivisions": case["mesh"][
                "effective_subdivisions"][:case["dimension"]],
            "design_order": design_order,
            "design_domain_identity": identity,
            "values": design_values,
        }
        Path(str(output_prefix) + ".design.json").write_text(
            json.dumps(design_document, indent=2, sort_keys=True) + "\n",
            encoding="utf-8",
        )
    if (application_result.returncode != 0 or args.no_realization or
            not case["realization"]["enabled"]):
        return application_result.returncode

    if case["dimension"] == 3:
        record_path = Path(str(output_prefix) + ".realization.json")
        try:
            _realize_density_field(
                case, memory_grid if realize_in_memory else
                Path(str(output_prefix) + ".vtu"), output_prefix
            )
        except (OSError, ValueError, RuntimeError) as error:
            print(f"3D voxel realization failed: {error}", file=sys.stderr)
            return 1
        if case["material_table"]:
            reanalysis_command = [
                sys.executable, str(REALIZATION_PATH / "regional_solid_q1.py"),
                str(resolved_path), str(record_path),
                str(Path(str(output_prefix) + ".reanalysis.json")),
            ]
            result = subprocess.run(reanalysis_command, check=False)
            if result.returncode != 0:
                print("3D regional solid reanalysis failed after voxel export.", file=sys.stderr)
                return result.returncode
            print("3D regional voxel solid and reanalysis exported.", file=sys.stderr)
            return 0
        reanalysis_command = [
            str(executable),
            "--solid-output", str(Path(str(output_prefix) + ".reanalysis.json")),
            "--linear-solver", case["linear_solver"],
            "--solver-tolerance", str(case["solver_options"]["relative_tolerance"]),
            "--solver-max-iterations",
            str(case["solver_options"]["maximum_iterations"]),
        ]
        if case["physics"] == "heat":
            reanalysis_command.extend([
                "--solid-heat-voxel-record", str(record_path),
                "--thermal-conductivity",
                str(case["material"]["thermal_conductivity"]),
                "--heat-source", str(case["load"]["heat_source"]),
                "--heat-source-regions-json",
                json.dumps(case["load"]["source_regions"], separators=(",", ":")),
                "--heat-sink-y-min",
                str(case["load"]["sink_patch_3d"]["ranges"]["y"][0]),
                "--heat-sink-y-max",
                str(case["load"]["sink_patch_3d"]["ranges"]["y"][1]),
                "--heat-sink-z-min",
                str(case["load"]["sink_patch_3d"]["ranges"]["z"][0]),
                "--heat-sink-z-max",
                str(case["load"]["sink_patch_3d"]["ranges"]["z"][1]),
            ])
        else:
            patch = case["load"]["patch"]
            reanalysis_command.extend([
                "--solid-voxel-record", str(record_path),
                "--young-modulus", str(case["material"]["young_modulus"]),
                "--poisson-ratio", str(case["material"]["poisson_ratio"]),
                "--vertical-traction", str(case["load"]["vertical_traction"]),
                "--load-patch-y-center", str(patch["center_y"]),
                "--load-patch-y-width", str(patch["width_y"]),
                "--load-patch-z-center", str(patch["center_z"]),
                "--load-patch-z-width", str(patch["width_z"]),
            ])
        reanalysis_result = subprocess.run(reanalysis_command, check=False)
        if reanalysis_result.returncode != 0:
            print("3D solid reanalysis failed after voxel export.", file=sys.stderr)
            return reanalysis_result.returncode
        print("3D voxel STL, binary mask, and solid reanalysis exported.",
              file=sys.stderr)
        return 0

    try:
        _realize_density_field(
            case, memory_grid if realize_in_memory else
            Path(str(output_prefix) + ".vtu"), output_prefix
        )
    except (OSError, ValueError, RuntimeError) as error:
        print(f"realization failed: {error}", file=sys.stderr)
        return 1
    if case["material_table"]:
        result = subprocess.run([
            sys.executable, str(REALIZATION_PATH / "regional_solid_2d_q1.py"),
            str(resolved_path), str(Path(str(output_prefix) + ".profile.json")),
            str(Path(str(output_prefix) + ".reanalysis.json")),
        ], check=False)
        if result.returncode != 0:
            print("2D regional solid reanalysis failed after profile export.", file=sys.stderr)
        return result.returncode
    if case["physics"] == "heat":
        sinks = case["load"]["sinks"]
        reanalysis_command = [
            str(executable),
            "--solid-heat-profile", str(Path(str(output_prefix) + ".profile.json")),
            "--solid-output", str(Path(str(output_prefix) + ".reanalysis.json")),
            "--thermal-conductivity",
            str(case["material"]["thermal_conductivity"]),
            "--heat-source", str(case["load"]["heat_source"]),
            "--heat-source-regions-json",
            json.dumps(case["load"]["source_regions"], separators=(",", ":")),
            "--linear-solver", case["linear_solver"],
            "--solver-tolerance", str(case["solver_options"]["relative_tolerance"]),
            "--solver-max-iterations",
            str(case["solver_options"]["maximum_iterations"]),
        ]
        if sinks:
            reanalysis_command.extend([
                "--heat-sink-y-patches-json",
                json.dumps(sinks, separators=(",", ":")),
            ])
        else:
            sink = case["load"]["sink"]
            reanalysis_command.extend([
                "--heat-sink-y-center", str(sink["center_y"]),
                "--heat-sink-y-width", str(sink["width_y"]),
            ])
        if sampled_source_path is not None:
            reanalysis_command.extend([
                "--heat-source-samples-csv", str(sampled_source_copy_path)
            ])
    elif case["benchmark"] in {"mbb_half", "mbb_full"}:
        reanalysis_command = [
            str(executable),
            ("--solid-mbb-full-profile" if case["benchmark"] == "mbb_full"
             else "--solid-mbb-profile"),
            str(Path(str(output_prefix) + ".profile.json")),
            "--solid-output", str(Path(str(output_prefix) + ".reanalysis.json")),
            "--young-modulus", str(case["material"]["young_modulus"]),
            "--poisson-ratio", str(case["material"]["poisson_ratio"]),
            "--point-force", str(case["load"]["point_force"]),
            "--solid-fe-degree",
            str(case["realization"]["solid_polynomial_degree"]),
            "--solid-refinement-level",
            str(case["realization"]["solid_refinement_level"]),
            "--linear-solver", case["linear_solver"],
            "--solver-tolerance", str(case["solver_options"]["relative_tolerance"]),
            "--solver-max-iterations",
            str(case["solver_options"]["maximum_iterations"]),
        ]
    else:
        reanalysis_command = [
            str(executable),
            "--solid-profile", str(Path(str(output_prefix) + ".profile.json")),
            "--solid-output", str(Path(str(output_prefix) + ".reanalysis.json")),
            "--young-modulus", str(case["material"]["young_modulus"]),
            "--poisson-ratio", str(case["material"]["poisson_ratio"]),
            "--vertical-traction", str(case["load"]["vertical_traction"]),
            "--load-patch-y-center", str(case["load"]["patch"]["center_y"]),
            "--load-patch-y-width", str(case["load"]["patch"]["width_y"]),
            "--linear-solver", case["linear_solver"],
            "--solver-tolerance", str(case["solver_options"]["relative_tolerance"]),
            "--solver-max-iterations",
            str(case["solver_options"]["maximum_iterations"]),
        ]
    reanalysis_result = subprocess.run(reanalysis_command, check=False)
    if reanalysis_result.returncode != 0:
        return reanalysis_result.returncode
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
