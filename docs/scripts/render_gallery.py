#!/usr/bin/env python3
"""Render gallery figures and metrics from TO_D2 case output files."""

import argparse
import base64
import json
import re
import shutil
import struct
import xml.etree.ElementTree as ET
import zlib
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont


CASES = [
    ("gallery-elasticity-2d", "Elastic cantilever", "Elasticity", 2),
    ("gallery-heat-2d", "Heat sink layout", "Heat conduction", 2),
    ("gallery-elasticity-3d", "3D elastic cantilever", "Elasticity", 3),
    ("gallery-heat-3d", "3D thermal conductor", "Heat conduction", 3),
]


def font(size, bold=False):
    candidates = [
        "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf" if bold else
        "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf",
        "/usr/share/fonts/truetype/liberation2/LiberationSans-Bold.ttf" if bold else
        "/usr/share/fonts/truetype/liberation2/LiberationSans-Regular.ttf",
    ]
    for path in candidates:
        if Path(path).exists():
            return ImageFont.truetype(path, size)
    return ImageFont.load_default()


def vtk_values(array):
    text = "".join((array.text or "").split())
    match = re.match(r"([A-Za-z0-9+/]+={1,2})(.*)", text)
    if not match:
        raise ValueError("VTU array is not VTK inline binary data")
    header = base64.b64decode(match.group(1))
    payload = base64.b64decode(match.group(2))
    number_of_blocks, block_size, last_block_size = struct.unpack_from("<III", header)
    compressed_sizes = struct.unpack_from(
        "<" + "I" * number_of_blocks, header, 12
    )
    chunks = []
    position = 0
    for size in compressed_sizes:
        chunks.append(zlib.decompress(payload[position:position + size]))
        position += size
    raw = b"".join(chunks)
    vtk_type = array.attrib["type"]
    formats = {
        "Float32": "f",
        "Float64": "d",
        "Int32": "i",
        "UInt8": "B",
    }
    code = formats[vtk_type]
    width = struct.calcsize(code)
    return [item[0] for item in struct.iter_unpack("<" + code, raw[:len(raw) // width * width])]


def array_named(parent, name):
    for array in parent.findall("DataArray"):
        if array.attrib.get("Name") == name:
            return array
    return None


def load_vtu(path):
    root = ET.parse(path).getroot()
    piece = root.find(".//Piece")
    point_array = root.find(".//Points/DataArray")
    points_raw = vtk_values(point_array)
    points = [tuple(points_raw[i:i + 3]) for i in range(0, len(points_raw), 3)]
    cells = piece.find("Cells")
    connectivity = vtk_values(array_named(cells, "connectivity"))
    offsets = vtk_values(array_named(cells, "offsets"))
    point_data = piece.find("PointData")
    cell_data = piece.find("CellData")
    density_array = array_named(point_data, "density") if point_data is not None else None
    density_is_point = density_array is not None
    if density_array is None and cell_data is not None:
        density_array = array_named(cell_data, "density")
    if density_array is None:
        raise ValueError(f"no density array in {path}")
    density = vtk_values(density_array)
    cells_out = []
    start = 0
    for offset in offsets:
        ids = [int(i) for i in connectivity[start:int(offset)]]
        cell_density = (
            sum(density[i] for i in ids) / len(ids)
            if density_is_point else density[len(cells_out)]
        )
        cells_out.append((ids, cell_density))
        start = int(offset)
    return points, cells_out


def palette(value, scheme):
    value = max(0.0, min(1.0, float(value)))
    # Improve visual separation at the intermediate densities common in these
    # coarse demonstration meshes while preserving the monotone 0-to-1 scale.
    value = value ** 0.62
    if scheme == "heat":
        low, high = (246, 250, 248), (10, 104, 118)
    else:
        low, high = (246, 249, 252), (28, 56, 91)
    return tuple(round(a + (b - a) * value) for a, b in zip(low, high))


def draw_header(draw, title, subtitle):
    draw.text((70, 42), title, font=font(38, True), fill=(23, 42, 62))
    draw.text((72, 94), subtitle, font=font(19), fill=(89, 109, 127))



def render_2d(points, cells, title, subtitle, scheme, output, load_patch=None):
    image = Image.new("RGB", (1440, 920), (246, 249, 251))
    draw = ImageDraw.Draw(image)
    draw_header(draw, title, subtitle)
    xs = [p[0] for p in points]
    ys = [p[1] for p in points]
    min_x, max_x, min_y, max_y = min(xs), max(xs), min(ys), max(ys)
    plot = (92, 170, 1230, 790)
    draw.rounded_rectangle((58, 145, 1260, 830), radius=24,
                           fill=(255, 255, 255), outline=(225, 232, 238), width=2)
    scale = min((plot[2] - plot[0]) / (max_x - min_x),
                (plot[3] - plot[1]) / (max_y - min_y))
    used_w, used_h = (max_x - min_x) * scale, (max_y - min_y) * scale
    ox = plot[0] + ((plot[2] - plot[0]) - used_w) / 2
    oy = plot[1] + ((plot[3] - plot[1]) - used_h) / 2

    def project(point):
        return (ox + (point[0] - min_x) * scale,
                oy + (max_y - point[1]) * scale)

    cell_outline = (193, 207, 218) if len(cells) <= 5000 else None
    for ids, value in cells:
        polygon = [project(points[i]) for i in ids]
        draw.polygon(polygon, fill=palette(value, scheme), outline=cell_outline)
    if load_patch is not None:
        center_y, width_y = load_patch
        top = project((max_x, center_y + 0.5 * width_y))[1]
        bottom = project((max_x, center_y - 0.5 * width_y))[1]
        edge_x = project((max_x, center_y))[0]
        accent = (197, 91, 54)
        # Mark only the loaded segment, then show downward traction vectors
        # distributed along that segment (the boundary itself is vertical).
        draw.line((edge_x, top, edge_x, bottom), fill=accent, width=5)
        draw.line((edge_x - 7, top, edge_x + 7, top), fill=accent, width=3)
        draw.line((edge_x - 7, bottom, edge_x + 7, bottom), fill=accent, width=3)
        for fraction in (0.25, 0.5, 0.75):
            y = top + fraction * (bottom - top)
            x = edge_x - 24
            draw.line((x, y - 15, x, y + 2), fill=accent, width=3)
            draw.polygon([(x, y + 8), (x - 6, y - 1), (x + 6, y - 1)],
                         fill=accent)
    draw.text((88, 842), "Final material density", font=font(17, True),
              fill=(54, 76, 96))
    bx, by, bw, bh = 330, 850, 420, 18
    for x in range(bw):
        draw.line((bx + x, by, bx + x, by + bh),
                  fill=palette(x / (bw - 1), scheme))
    draw.text((bx, by + 24), "0 · void", font=font(15), fill=(89, 109, 127))
    draw.text((bx + bw - 74, by + 24), "solid · 1", font=font(15),
              fill=(89, 109, 127))
    draw.text((970, 855), "Q1 conformal mesh", font=font(15),
              fill=(89, 109, 127))
    image.save(output, optimize=True)



def render_stl_isometric(stl_path, title, subtitle, output):
    """Render a realized part directly from its STL mesh using PyVista/VTK."""
    try:
        import pyvista as pv
    except ImportError as error:
        raise RuntimeError(
            "STL preview rendering requires PyVista; install "
            "docs/requirements-visualization.txt"
        ) from error
    mesh = pv.read(stl_path)
    if not isinstance(mesh, pv.PolyData) or mesh.n_cells == 0:
        raise ValueError(f"STL contains no renderable triangles: {stl_path}")
    plotter = pv.Plotter(off_screen=True, window_size=(1324, 685))
    plotter.set_background("#f4f7fa")
    plotter.add_mesh(
        mesh,
        color="#28749b",
        # Static gallery thumbnails should read as manufactured solids.  The
        # interactive viewer separately exposes opacity and clipping for
        # internal inspection; translucent overlapping voxel faces obscure
        # the actual STL silhouette in a fixed isometric image.
        opacity=1.0,
        show_edges=False,
        smooth_shading=False,
        ambient=0.22,
        diffuse=0.78,
        specular=0.08,
        specular_power=20,
    )
    plotter.view_isometric()
    plotter.camera.parallel_projection = True
    # Keep the full part in frame: the STL can be strongly anisotropic (e.g.
    # the 16 x 16 x 32 cantilever), and an aggressive zoom clips its ends.
    plotter.camera.zoom(0.82)
    plotter.enable_anti_aliasing("ssaa")
    pixels = plotter.screenshot(return_img=True)
    plotter.close()

    image = Image.new("RGB", (1440, 920), (246, 249, 251))
    draw = ImageDraw.Draw(image)
    draw_header(draw, title, subtitle + " · realized STL isometric view")
    draw.rounded_rectangle((58, 145, 1382, 830), radius=24,
                           fill=(255, 255, 255), outline=(225, 232, 238), width=2)
    image.paste(Image.fromarray(pixels[:, :, :3]), (59, 146))
    draw = ImageDraw.Draw(image)
    draw.rounded_rectangle((58, 145, 1382, 830), radius=24,
                           outline=(225, 232, 238), width=2)
    draw.text((86, 858), "Realized STL surface", font=font(15, True),
              fill=(54, 76, 96))
    draw.text((875, 858), subtitle, font=font(15), fill=(89, 109, 127))
    image.save(output, optimize=True)


def render_linked_stl_previews(data_output):
    """Refresh every linked 3D case preview from its realized STL surface."""
    previews = [
        ("elasticity-q2-assembled-3d-8x6x4/realization/solid.stl",
         "Q2 3D elastic cantilever", "8 × 6 × 4 · realized Q2 STL",
         "elasticity-q2-assembled-3d-8x6x4/elasticity-q2-3d-8x6x4.png"),
        ("heat-response-constraints/3d/realization/solid.stl",
         "3D heat response case", "Threshold-realized heat STL",
         "heat-response-constraints/heat-response-constraint-3d.png"),
        ("heat-response-constraints/3d/refined/realization/solid.stl",
         "Refined 3D heat conductor", "16 × 16 × 16 · 60 updates · realized STL",
         "heat-response-constraints/heat-response-constraint-3d-refined.png"),
        ("heat-source-cases-3d/realization/solid.stl",
         "3D heat source cases", "8 × 6 × 4 · realized STL",
         "heat-source-cases-3d/density-3d.png"),
        ("heat-worst-case-aggregation/realization/solid.stl",
         "3D worst-case heat conductor", "8 × 6 × 4 · realized STL",
         "heat-worst-case-aggregation/worst-case-heat-3d.png"),
    ]
    for stl_relative, title, subtitle, image_relative in previews:
        stl_path = data_output / stl_relative
        image_path = data_output / image_relative
        if stl_path.exists() and image_path.exists():
            render_stl_isometric(stl_path, title, subtitle, image_path)


def read_history(path):
    import csv
    with path.open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def render_convergence(run_paths, output):
    image = Image.new("RGB", (1440, 780), (246, 249, 251))
    draw = ImageDraw.Draw(image)
    draw_header(draw, "Optimization histories", "Objective normalized by each run's initial value")
    chart = (112, 190, 1260, 650)
    draw.rounded_rectangle((58, 145, 1382, 710), radius=24,
                           fill=(255, 255, 255), outline=(225, 232, 238), width=2)
    left, top, right, bottom = chart
    for fraction in (0, .25, .5, .75, 1):
        y = bottom - fraction * (bottom - top)
        draw.line((left, y, right, y), fill=(229, 235, 240), width=1)
        draw.text((64, y - 9), f"{fraction:.2f}", font=font(13), fill=(110, 126, 141))
    draw.line((left, top, left, bottom), fill=(140, 158, 174), width=2)
    draw.line((left, bottom, right, bottom), fill=(140, 158, 174), width=2)
    colors = [(35, 89, 135), (10, 132, 145), (132, 86, 165), (213, 127, 48)]
    legend_y = 170
    for case_index, (name, label, _, _) in enumerate(CASES):
        prefix = run_paths[name]
        history = read_history(Path(str(prefix) + ".csv"))
        objective = "objective" if "objective" in history[0] else "compliance"
        first = float(history[0][objective])
        values = [float(row[objective]) / first for row in history]
        points = []
        for i, value in enumerate(values):
            x = left + (i / max(1, len(values) - 1)) * (right - left)
            y = bottom - max(0.0, min(1.05, value)) / 1.05 * (bottom - top)
            points.append((x, y))
        draw.line(points, fill=colors[case_index], width=4)
        draw.ellipse((left + case_index * 285, legend_y, left + 14 + case_index * 285,
                      legend_y + 14), fill=colors[case_index])
        draw.text((left + 22 + case_index * 285, legend_y - 3), label,
                  font=font(14), fill=(64, 82, 100))
    draw.text((left, bottom + 18), "Iteration", font=font(15), fill=(89, 109, 127))
    image.save(output, optimize=True)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--runs-root", type=Path, default=Path("build/gallery-runs"))
    parser.add_argument("--output", type=Path, default=Path("docs/assets"))
    parser.add_argument(
        "--mvp-run-dir",
        type=Path,
        default=Path("build/stage1-center20-cpu"),
    )
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    data_output = args.output / "data"
    data_output.mkdir(parents=True, exist_ok=True)
    results = []
    run_paths = {}
    realized_3d_cases = {
        "gallery-elasticity-3d": {
            "stl": data_output / "elasticity-cantilever-16x16x32-realization/solid.stl",
            "resolved": data_output / "elasticity-cantilever-16x16x32-realization/resolved.json",
            "history": data_output / "elasticity-cantilever-16x16x32-realization/history.csv",
            "title": "Refined 3D elastic cantilever",
            "subtitle": "16 × 16 × 32 · threshold-realized STL",
        },
        "gallery-heat-3d": {
            "stl": data_output / "heat-response-constraints/3d/refined/realization/solid.stl",
            "resolved": data_output / "heat-response-constraints/3d/refined/heat-mean-temperature-constraint-3d-refined.resolved.json",
            "history": data_output / "heat-response-constraints/3d/refined/heat-mean-temperature-constraint-3d-refined.csv",
            "title": "Refined 3D heat conductor",
            "subtitle": "16 × 16 × 16 · 60 updates · realized STL",
        },
    }
    for name, label, physics, dimension in CASES:
        prefix = args.runs_root / name / name
        resolved = json.loads(Path(str(prefix) + ".resolved.json").read_text())
        history = read_history(Path(str(prefix) + ".csv"))
        points, cells = (load_vtu(Path(str(prefix) + ".vtu")) if dimension == 2
                         else ([], []))
        image_path = args.output / f"{name}.png"
        title = f"{label} · {dimension}D"
        subtitle = (f"MMA · matrix-free CG-Jacobi · {resolved['mesh']['nx']} × "
                    f"{resolved['mesh']['ny']}" +
                    (f" × {resolved['mesh']['nz']}" if dimension == 3 else "") +
                    " cells")
        if dimension == 2:
            render_2d(points, cells, title, subtitle,
                      "heat" if physics.startswith("Heat") else "elasticity", image_path)
            display_resolved, display_history = resolved, history
        else:
            # The public 3D gallery must show the threshold-realized solid, not
            # an image assembled from density-grid slices or cell planes.
            realized = realized_3d_cases[name]
            if not realized["stl"].exists():
                raise FileNotFoundError(
                    f"3D gallery previews require a realized STL: {realized['stl']}"
                )
            render_stl_isometric(realized["stl"], realized["title"],
                                 realized["subtitle"], image_path)
            display_resolved = json.loads(realized["resolved"].read_text())
            display_history = read_history(realized["history"])
        history_path = Path(str(prefix) + ".csv")
        resolved_path = Path(str(prefix) + ".resolved.json")
        shutil.copy2(history_path, data_output / f"{name}-history.csv")
        shutil.copy2(resolved_path, data_output / f"{name}.resolved.json")
        objective = ("objective" if "objective" in display_history[0]
                     else "compliance")
        first = float(display_history[0][objective])
        final = float(display_history[-1][objective])
        results.append({
            "name": name,
            "title": (realized_3d_cases[name]["title"] if dimension == 3 else label),
            "physics": display_resolved.get("physics", physics),
            "dimension": dimension,
            "optimizer": display_resolved["optimizer"],
            "linear_solver": display_resolved["linear_solver"],
            "operator_representation": display_resolved["operator_representation"],
            "backend": display_resolved["backend"],
            "mesh": display_resolved["mesh"],
            "iterations": int(display_history[-1]["iteration"]),
            "initial_objective": first,
            "final_objective": final,
            "objective_reduction_percent": 100.0 * (first - final) / first,
            "final_volume_fraction": float(display_history[-1]["volume_fraction"]),
            "image": f"assets/{name}.png",
            "history_csv": (f"assets/data/{name}-history.csv" if dimension == 2 else
                            f"assets/{realized_3d_cases[name]['history'].relative_to(args.output)}"),
            "resolved_config": (f"assets/data/{name}.resolved.json" if dimension == 2 else
                                f"assets/{realized_3d_cases[name]['resolved'].relative_to(args.output)}"),
        })
        run_paths[name] = prefix
    render_convergence(run_paths, args.output / "convergence.png")
    reference_stl = data_output / "elasticity-cantilever-16x16x32-realization/solid.stl"
    if reference_stl.exists():
        render_stl_isometric(
            reference_stl,
            "Refined 3D elastic cantilever",
            "16 × 16 × 32 · 15 iterations · centered load patch",
            args.output / "elasticity-cantilever-16x16x32-center-load.png",
        )
        render_stl_isometric(
            reference_stl,
            "Realized 3D elastic cantilever",
            "16 × 16 × 32 · threshold 0.5 · attached load and clamp cells",
            args.output / "elasticity-cantilever-16x16x32-realization.png",
        )
    stl_path = data_output / "mvp-cantilever-solid/cpu/solid.stl"
    if stl_path.exists():
        render_stl_isometric(
            stl_path,
            "Realized cantilever solid",
            "80 × 40 · threshold 0.5",
            args.output / "mvp-cantilever-solid-stl.png",
        )
    mvp_vtu = args.mvp_run_dir / "mvp-cantilever-solid.vtu"
    if mvp_vtu.exists():
        points, cells = load_vtu(mvp_vtu)
        render_2d(
            points,
            cells,
            "Stage 1 CPU MVP · 2D elasticity",
            "80 × 40 cells · final density before threshold realization · centered 20% edge load",
            "elasticity",
            args.output / "mvp-cantilever-solid-density.png",
            load_patch=(0.5, 0.2),
        )
    heat_realization_stl = data_output / "heat-volume-to-sink-3d-realization/solid.stl"
    heat_realization_resolved = (
        data_output / "heat-volume-to-sink-3d-realization/resolved.json"
    )
    if heat_realization_stl.exists() and heat_realization_resolved.exists():
        resolved = json.loads(heat_realization_resolved.read_text())
        mesh = resolved["mesh"]
        render_stl_isometric(
            heat_realization_stl,
            "3D heat volume-to-sink design",
            f"{mesh['nx']} × {mesh['ny']} × {mesh['nz']} · "
            f"{resolved['optimization']['iterations']} optimization iterations · "
            f"threshold {resolved['realization']['threshold']}",
            args.output / "heat-volume-to-sink-3d-realization.png",
        )
    large_stl = data_output / "elasticity-cantilever-64x32x32-largecpu/matrix-free/solid.stl"
    if large_stl.exists():
        render_stl_isometric(
            large_stl,
            "Large CPU · 3D elasticity cantilever",
            "64 × 32 × 32 · 20 iterations · assembled/matrix-free comparison",
            args.output / "elasticity-cantilever-64x32x32-largecpu.png",
        )
    render_linked_stl_previews(data_output)
    (args.output / "results.json").write_text(
        json.dumps(results, indent=2) + "\n", encoding="utf-8"
    )


if __name__ == "__main__":
    main()
