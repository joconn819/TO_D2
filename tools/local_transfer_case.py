"""Case validation and execution for structured problems with a separate analysis mesh."""
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import re
import subprocess
import tempfile
import xml.etree.ElementTree as ET


def validate_local_transfer_case(case):
    fields = {"schema_version", "name", "physics", "benchmark", "mesh",
              "material", "load", "optimization", "analysis_refinement", "outputs"}
    heat = case.get("benchmark") in ("local_heat_transfer", "local_heat_transfer_3d")
    three_d = case.get("benchmark") in ("local_heat_transfer_3d", "local_elasticity_transfer_3d")
    if (set(case) != fields or case["schema_version"] != 1 or
            case["physics"] != ("heat" if heat else "elasticity")):
        raise ValueError("invalid local transfer case fields")
    if not isinstance(case["name"], str) or not re.fullmatch(r"[A-Za-z0-9_-]+", case["name"]):
        raise ValueError("invalid local heat case name")
    mesh, material, load = case["mesh"], case["material"], case["load"]
    opt, refinement, outputs = case["optimization"], case["analysis_refinement"], case["outputs"]
    for value, keys in ((mesh, ({"nx", "ny", "nz", "width", "height", "depth", "roles"} if three_d else
                                {"nx", "ny", "width", "height", "roles"})),
                        (material, {"conductivity", "void_conductivity"} if heat else
                         {"young_modulus", "void_modulus", "poisson_ratio"}),
                        (load, {"source", "sink"} if heat else
                         {"vertical_traction", "clamp", "loaded"}),
                        (opt, {"iterations", "volume_fraction", "filter_radius", "move_limit"}),
                        (refinement, ({"schedule"} | (set(refinement) &
                                      {"fixed_parents", "relative_energy_tolerance",
                                       "relative_gradient_tolerance"})
                                      if isinstance(refinement, dict) else {"schedule"})),
                        (outputs, {"directory"})):
        if not isinstance(value, dict) or set(value) != keys:
            raise ValueError("invalid local heat case section")
    number = lambda x: type(x) in (int, float) and math.isfinite(x)
    if any(type(mesh[k]) is not int or mesh[k] < 1 for k in (("nx", "ny", "nz") if three_d else ("nx", "ny"))):
        raise ValueError("invalid local heat grid")
    count = mesh["nx"] * mesh["ny"] * (mesh["nz"] if three_d else 1)
    if count > (216 if three_d else 100000) or not isinstance(mesh["roles"], list) or len(mesh["roles"]) != count:
        raise ValueError("invalid local heat role count")
    if any(type(r) is not int or r not in (-1, 0, 1) for r in mesh["roles"]) or 0 not in mesh["roles"]:
        raise ValueError("local heat roles must contain design cells")
    modulus = material["conductivity"] if heat else material["young_modulus"]
    floor = material["void_conductivity"] if heat else material["void_modulus"]
    if any(not number(v) or v <= 0 for v in
           (mesh["width"], mesh["height"], mesh["depth"] if three_d else 1, modulus, floor, opt["filter_radius"], opt["move_limit"])):
        raise ValueError("invalid local transfer dimensions or parameters")
    if modulus <= floor or opt["move_limit"] > 1:
        raise ValueError("invalid material or move limit")
    if heat:
        if load["sink"] != "left" or not number(load["source"]) or load["source"] == 0:
            raise ValueError("local heat requires a left sink and nonzero source")
    elif ((load["clamp"], load["loaded"]) not in (("left", "right"), ("bottom_ends", "top")) or
          not number(load["vertical_traction"]) or load["vertical_traction"] == 0 or
          not number(material["poisson_ratio"]) or not -1 < material["poisson_ratio"] < .5):
        raise ValueError("invalid local elasticity material or boundary conditions")
    if not heat and load["clamp"] == "bottom_ends" and mesh["nx"] % 20:
        raise ValueError("bridge supports require a span grid divisible by 20")
    if type(opt["iterations"]) is not int or opt["iterations"] < 1 or not (
            number(opt["volume_fraction"]) and .001 <= opt["volume_fraction"] <= 1):
        raise ValueError("invalid local heat optimization settings")
    schedule = refinement["schedule"]
    if not isinstance(schedule, list) or not schedule:
        raise ValueError("local heat refinement requires a schedule")
    previous = -1
    policies = ("coarse", "local", "uniform", "p", "hp", "adaptive", "adaptive_hp",
                "adaptive_patch", "fixed_patch", "adaptive_energy")
    if heat:
        policies += ("adaptive_weighted",)
    for entry in schedule:
        if (not isinstance(entry, dict) or set(entry) != {"iteration", "policy"} or
                type(entry["iteration"]) is not int or not previous < entry["iteration"] < opt["iterations"] or
                entry["policy"] not in policies):
            raise ValueError("invalid local heat refinement schedule")
        if entry["policy"] in ("adaptive_patch", "fixed_patch", "adaptive_energy") and (count > 512 or
                (not heat and load["clamp"] != "left")):
            raise ValueError("patch policy requires at most 512 cells and standard boundaries")
        previous = entry["iteration"]
    if schedule[0]["iteration"] != 0:
        raise ValueError("local heat refinement must start at iteration zero")
    fixed = any(entry["policy"] == "fixed_patch" for entry in schedule)
    parents = refinement.get("fixed_parents")
    if fixed:
        if (not isinstance(parents, list) or not parents or
                any(type(p) is not int or not 0 <= p < count for p in parents) or
                len(set(parents)) != len(parents)):
            raise ValueError("fixed patch requires unique in-range fixed_parents")
    elif "fixed_parents" in refinement:
        raise ValueError("fixed_parents requires a fixed_patch schedule")
    energy = any(entry["policy"] == "adaptive_energy" for entry in schedule)
    tolerance = refinement.get("relative_energy_tolerance")
    if energy:
        if not number(tolerance) or not 0 < tolerance < 1:
            raise ValueError("adaptive_energy requires relative_energy_tolerance in (0, 1)")
    elif "relative_energy_tolerance" in refinement:
        raise ValueError("relative_energy_tolerance requires an adaptive_energy schedule")
    if "relative_gradient_tolerance" in refinement:
        gradient_tolerance = refinement["relative_gradient_tolerance"]
        if not energy or not number(gradient_tolerance) or not 0 < gradient_tolerance < 1:
            raise ValueError("relative_gradient_tolerance requires adaptive_energy and a value in (0, 1)")
    if not isinstance(outputs["directory"], str) or not outputs["directory"]:
        raise ValueError("invalid local heat output directory")
    return case


def policy_at(schedule, iteration):
    return next(item["policy"] for item in reversed(schedule) if item["iteration"] <= iteration)


def projected_step(design, gradient, volume_gradient, target, move):
    scale = max(map(abs, gradient))
    if scale == 0:
        return design[:]
    trial = [x - move * g / scale for x, g in zip(design, gradient)]
    lower = [max(.001, x - move) for x in design]
    upper = [min(1., x + move) for x in design]

    def candidate(multiplier):
        return [min(hi, max(lo, x - multiplier * g))
                for x, g, lo, hi in zip(trial, volume_gradient, lower, upper)]

    def volume(values):
        return sum(x * g for x, g in zip(values, volume_gradient))

    lo, hi = -1., 1.
    for _ in range(100):
        if volume(candidate(lo)) >= target and volume(candidate(hi)) <= target:
            break
        lo *= 2
        hi *= 2
    else:
        raise ValueError("local heat volume target is unreachable within move bounds")
    for _ in range(100):
        mid = (lo + hi) / 2
        if volume(candidate(mid)) > target:
            lo = mid
        else:
            hi = mid
    return candidate(hi)


def write_density_vtu(path, mesh, density):
    nx, ny = mesh["nx"], mesh["ny"]
    root = ET.Element("VTKFile", type="UnstructuredGrid", version="0.1", byte_order="LittleEndian")
    piece = ET.SubElement(ET.SubElement(root, "UnstructuredGrid"), "Piece",
                          NumberOfPoints=str((nx+1)*(ny+1)), NumberOfCells=str(nx*ny))

    def array(parent, name, kind, values, components=1):
        attrs = {"type": kind, "format": "ascii", "NumberOfComponents": str(components)}
        if name:
            attrs["Name"] = name
        ET.SubElement(parent, "DataArray", attrs).text = " ".join(map(str, values))

    points = ET.SubElement(piece, "Points")
    array(points, None, "Float64",
          (v for j in range(ny+1) for i in range(nx+1)
           for v in (i*mesh["width"]/nx, j*mesh["height"]/ny, 0)), 3)
    cells = ET.SubElement(piece, "Cells")
    connectivity = []
    for j in range(ny):
        for i in range(nx):
            p = j*(nx+1)+i
            connectivity.extend((p, p+1, p+nx+2, p+nx+1))
    array(cells, "connectivity", "Int64", connectivity)
    array(cells, "offsets", "Int64", range(4, 4*nx*ny+1, 4))
    array(cells, "types", "UInt8", [9]*(nx*ny))
    array(ET.SubElement(piece, "CellData"), "density", "Float64", density)
    ET.ElementTree(root).write(path, encoding="utf-8", xml_declaration=True)


def write_density_vtu_3d(path, mesh, density):
    nx, ny, nz = (mesh[k] for k in ("nx", "ny", "nz"))
    root = ET.Element("VTKFile", type="UnstructuredGrid", version="0.1", byte_order="LittleEndian")
    piece = ET.SubElement(ET.SubElement(root, "UnstructuredGrid"), "Piece",
                          NumberOfPoints=str((nx+1)*(ny+1)*(nz+1)), NumberOfCells=str(nx*ny*nz))

    def array(parent, name, kind, values, components=1):
        attrs = {"type": kind, "format": "ascii", "NumberOfComponents": str(components)}
        if name:
            attrs["Name"] = name
        ET.SubElement(parent, "DataArray", attrs).text = " ".join(map(str, values))

    points = ET.SubElement(piece, "Points")
    array(points, None, "Float64",
          (v for k in range(nz+1) for j in range(ny+1) for i in range(nx+1)
           for v in (i*mesh["width"]/nx, j*mesh["height"]/ny, k*mesh["depth"]/nz)), 3)
    cells = ET.SubElement(piece, "Cells")
    stride, layer = nx+1, (nx+1)*(ny+1)
    connectivity = []
    for k in range(nz):
        for j in range(ny):
            for i in range(nx):
                p = k*layer+j*stride+i
                face = (p, p+1, p+stride+1, p+stride)
                connectivity.extend((*face, *(v+layer for v in face)))
    array(cells, "connectivity", "Int64", connectivity)
    array(cells, "offsets", "Int64", range(8, 8*nx*ny*nz+1, 8))
    array(cells, "types", "UInt8", [12]*(nx*ny*nz))
    array(ET.SubElement(piece, "CellData"), "density", "Float64", density)
    ET.ElementTree(root).write(path, encoding="utf-8", xml_declaration=True)


def run_local_transfer_case(case, args):
    if args.backend not in (None, "serial"):
        raise ValueError("local transfer requires the serial backend")
    mesh, mat, load, opt = (case[k] for k in ("mesh", "material", "load", "optimization"))
    three_d = "nz" in mesh
    schedule = case["analysis_refinement"]["schedule"]
    identity = hashlib.sha256(json.dumps(case, sort_keys=True).encode()).hexdigest()
    design = [opt["volume_fraction"]] * mesh["roles"].count(0)
    history, start = [], 0
    if args.resume_from:
        checkpoint = json.loads(Path(args.resume_from).read_text())
        if checkpoint.get("identity") != identity or checkpoint.get("version") != 1:
            raise ValueError("local heat checkpoint identity mismatch")
        design, history, start = checkpoint["design"], checkpoint["history"], checkpoint["iteration"]
        if len(design) != mesh["roles"].count(0) or len(history) != start:
            raise ValueError("invalid local heat checkpoint")
    stop = (opt["iterations"] if args.stop_after_iteration is None
            else args.stop_after_iteration)
    if not 0 <= start <= stop <= opt["iterations"]:
        raise ValueError("invalid local heat stop iteration")
    output = Path(args.output_dir or case["outputs"]["directory"]).resolve()
    output.mkdir(parents=True, exist_ok=True)
    prefix = output / case["name"]
    executable = str(Path(args.executable).resolve())

    def invoke(policy, parents=None):
        physical_load = ({"source": load["source"]} if case["physics"] == "heat" else
                         {"vertical_traction": load["vertical_traction"]})
        if case["physics"] == "elasticity" and load["clamp"] == "bottom_ends":
            physical_load["bridge_support"] = True
        request = dict(mesh, **mat, **physical_load, policy=policy, design=design,
                       filter_radius=opt["filter_radius"])
        if parents is not None:
            request["fixed_parents"] = parents
        with tempfile.NamedTemporaryFile(mode="w", suffix=".json") as stream:
            json.dump(request, stream)
            stream.flush()
            option = "--local-" + case["physics"] + "-transfer"
            if case["benchmark"] in ("local_heat_transfer_3d", "local_elasticity_transfer_3d"):
                option += "-3d"
            result = subprocess.run([executable, option, stream.name],
                                    capture_output=True, text=True, check=False)
        if result.returncode:
            raise ValueError(f"local transfer solve failed: {result.stderr.strip()}")
        values = json.loads(result.stdout)
        if not math.isfinite(values["free_residual"]) or values["free_residual"] > 1e-8:
            raise ValueError("local heat solve residual exceeds tolerance")
        if (any(not math.isfinite(values[key]) for key in ("compliance", "volume")) or
                any(not math.isfinite(v) for key in ("gradient", "volume_gradient", "physical_density")
                    for v in values[key])):
            raise ValueError("nonfinite local heat response")
        return values

    def evaluate(policy):
        if policy == "fixed_patch":
            return invoke(policy, case["analysis_refinement"]["fixed_parents"])
        if policy != "adaptive_energy":
            return invoke(policy)
        reference = invoke("uniform")
        pilot = invoke("patch_pilot")
        scores = pilot["patch_scores"]
        count = len(mesh["roles"])
        if len(scores) != count or any(not math.isfinite(s) or s < 0 for s in scores):
            raise ValueError("invalid patch scores")
        order = sorted(range(count), key=lambda i: -scores[i])
        size = max(1, (count + (7 if three_d else 3)) // (8 if three_d else 4))
        tolerance = case["analysis_refinement"]["relative_energy_tolerance"]
        gradient_tolerance = case["analysis_refinement"].get("relative_gradient_tolerance")
        trials = 0
        while True:
            trials += 1
            if size == count:
                values = dict(reference, selected_parents=order)
            else:
                values = invoke("fixed_patch", order[:size])
            error = (reference["compliance"]-values["compliance"])/reference["compliance"]
            if error < -1e-8:
                raise ValueError("nested compliance ordering failed")
            error = max(0., error)
            gradient_error = (max(abs(a-b) for a, b in zip(values["gradient"], reference["gradient"])) /
                              max(1e-30, max(map(abs, reference["gradient"]))))
            if error <= tolerance and (gradient_tolerance is None or gradient_error <= gradient_tolerance):
                result = dict(values, relative_uniform_energy_error=error,
                              uniform_reference_compliance=reference["compliance"],
                              energy_trial_count=trials)
                if gradient_tolerance is not None:
                    result["relative_uniform_gradient_error"] = gradient_error
                return result
            size = min(count, 2*size)

    def record(iteration, policy, values, change):
        row = dict(iteration=iteration, policy=policy, compliance=values["compliance"],
                    volume=values["volume"], max_design_change=change,
                    free_residual=values["free_residual"], analysis_cells=values["analysis_cells"],
                    design_cells=values["design_cells"], degrees_of_freedom=values["degrees_of_freedom"])
        if any(entry["policy"] in ("adaptive", "adaptive_hp", "adaptive_weighted", "adaptive_patch", "fixed_patch", "adaptive_energy") for entry in schedule):
            row["selected_parents"] = json.dumps(values.get("selected_parents", []),
                                                  separators=(",", ":"))
        if any(entry["policy"] == "adaptive_energy" for entry in schedule):
            for key in ("relative_uniform_energy_error", "uniform_reference_compliance", "energy_trial_count"):
                row[key] = values.get(key, "")
            if "relative_gradient_tolerance" in case["analysis_refinement"]:
                row["relative_uniform_gradient_error"] = values.get("relative_uniform_gradient_error", "")
        return row

    def checkpoint_write(iteration):
        if args.checkpoint_file:
            path = Path(args.checkpoint_file)
            path.parent.mkdir(parents=True, exist_ok=True)
            temporary = path.with_name(path.name + ".tmp")
            temporary.write_text(json.dumps(dict(version=1, identity=identity, iteration=iteration,
                                                 design=design, history=history), indent=2) + "\n")
            os.replace(temporary, path)

    change = 0. if not history else history[-1]["next_change"]
    for iteration in range(start, stop):
        policy = policy_at(schedule, iteration)
        values = evaluate(policy)
        row = record(iteration, policy, values, change)
        updated = projected_step(design, values["gradient"], values["volume_gradient"],
                                 opt["volume_fraction"], opt["move_limit"])
        change = max(abs(a-b) for a, b in zip(design, updated))
        row["next_change"] = change
        history.append(row)
        design = updated
        checkpoint_write(iteration + 1)
    policy = policy_at(schedule, stop)
    values = evaluate(policy)
    history.append(record(stop, policy, values, change))
    Path(str(prefix) + ".resolved.json").write_text(json.dumps(case, indent=2) + "\n")
    with Path(str(prefix) + ".csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=[k for k in history[0] if k != "next_change"],
                                extrasaction="ignore")
        writer.writeheader()
        writer.writerows(history)
    if args.design_output == "final":
        with Path(str(prefix) + ".design.csv").open("w", newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow(("active_design_index", "design_value"))
            writer.writerows(enumerate(design))
    if args.density_output != "none":
        writer = write_density_vtu_3d if "nz" in mesh else write_density_vtu
        writer(Path(str(prefix) + ".vtu"), mesh, values["physical_density"])
    summary = dict(schema_version=1, physics=case["physics"], iterations=stop,
                   stop_reason="iteration_limit" if stop == opt["iterations"] else "checkpoint",
                   final_objective=values["compliance"], volume_fraction=values["volume"],
                   final_policy=policy, free_residual=values["free_residual"])
    Path(str(prefix) + ".optimization.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary))
    return 0
