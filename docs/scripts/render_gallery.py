#!/usr/bin/env python3
"""Render gallery figures and metrics from TO_D2 case output files."""

import argparse
import base64
import json
import math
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


def density_face_rgba(value, scheme):
    """Return a nearly opaque density color for readable filled voxel faces."""
    value = max(0.0, min(1.0, float(value)))
    return (*palette(value, scheme), round(205 + 42 * value))


def isometric_face_specs(points, cells, *, include_internal=True, cutaway=False,
                         complete_voxels=False, minimum_density=0.08):
    """Return isometric voxel faces, with an optional quarter-domain cutaway."""
    records = []
    for ids, value in cells:
        vertices = [points[i] for i in ids]
        bounds = tuple((min(p[axis] for p in vertices),
                        max(p[axis] for p in vertices)) for axis in range(3))
        center = tuple((lo + hi) * 0.5 for lo, hi in bounds)
        records.append({"bounds": bounds, "center": center, "value": value})
    if not records:
        raise ValueError("3D isometric renderer requires at least one cell")
    axes = [sorted({record["center"][axis] for record in records}) for axis in range(3)]
    axis_indices = [{value: index for index, value in enumerate(axis)} for axis in axes]
    index = {tuple(axis_indices[axis][record["center"][axis]] for axis in range(3)): record
             for record in records}
    retained = set(index)
    if cutaway:
        cut_x = max(1, len(axes[0]) // 2)
        cut_y = max(1, len(axes[1]) // 2)
        retained = {key for key in index
                    if not (key[0] < cut_x and key[1] < cut_y)}
        if not retained:
            retained = set(index)
    active = {key for key, record in index.items()
              if key in retained and record["value"] >= minimum_density}
    if not active:
        active = retained

    # The camera looks from (-x, -y, +z). Complete-voxel mode draws all six
    # quadrilateral faces for each cell, so interior cells are full translucent
    # voxels instead of only exposed parts of the exterior shell.
    directions = (
        ((0, -1), (0, 1), (1, -1), (1, 1), (2, -1), (2, 1))
        if complete_voxels else ((0, -1), (1, -1), (2, 1))
    )
    face_specs = []
    for key in sorted(active):
        record = index[key]
        (x0, x1), (y0, y1), (z0, z1) = record["bounds"]
        face_vertices = {
            (0, -1): [(x0, y0, z0), (x0, y1, z0), (x0, y1, z1), (x0, y0, z1)],
            (0, 1): [(x1, y0, z0), (x1, y1, z0), (x1, y1, z1), (x1, y0, z1)],
            (1, -1): [(x0, y0, z0), (x1, y0, z0), (x1, y0, z1), (x0, y0, z1)],
            (1, 1): [(x0, y1, z0), (x1, y1, z0), (x1, y1, z1), (x0, y1, z1)],
            (2, -1): [(x0, y0, z0), (x1, y0, z0), (x1, y1, z0), (x0, y1, z0)],
            (2, 1): [(x0, y0, z1), (x1, y0, z1), (x1, y1, z1), (x0, y1, z1)],
        }
        for axis, step in directions:
            neighbor = list(key)
            neighbor[axis] += step
            if not include_internal and tuple(neighbor) in active:
                continue
            polygon = face_vertices[(axis, step)]
            depth = sum(-p[0] - p[1] + p[2] for p in polygon) / len(polygon)
            face_specs.append((depth, polygon, record["value"]))
    return face_specs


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


def horizontal_slice_polygon(points, ids):
    """Return the four lower-z vertices of a structured VTK hexahedron."""
    if len(ids) != 8:
        raise ValueError("horizontal density slices require hexahedral cells")
    z_values = [points[index][2] for index in ids]
    z_min, z_max = min(z_values), max(z_values)
    tolerance = max(1.0, abs(z_max - z_min)) * 1e-9
    face = [points[index] for index in ids
            if abs(points[index][2] - z_min) <= tolerance]
    if len(face) != 4:
        raise ValueError("hexahedral cell does not have a four-vertex horizontal face")
    center_x = sum(point[0] for point in face) / 4.0
    center_y = sum(point[1] for point in face) / 4.0
    face.sort(key=lambda point: math.atan2(point[1] - center_y,
                                          point[0] - center_x))
    return face


def render_3d_slices(points, cells, title, subtitle, scheme, output):
    image = Image.new("RGB", (1440, 920), (246, 249, 251))
    draw = ImageDraw.Draw(image)
    draw_header(draw, title, subtitle + " · horizontal material-density slices")
    xs = [p[0] for p in points]
    ys = [p[1] for p in points]
    zs = [p[2] for p in points]
    min_x, max_x, min_y, max_y = min(xs), max(xs), min(ys), max(ys)
    min_z, max_z = min(zs), max(zs)
    groups = {}
    for ids, value in cells:
        zc = sum(points[i][2] for i in ids) / len(ids)
        groups.setdefault(round(zc, 8), []).append((ids, value))
    layers = sorted(groups)
    left, panel_gap, panel_w = 76, 24, (1288 - 24 * (len(layers) - 1)) / len(layers)
    top, bottom = 205, 754
    draw.rounded_rectangle((58, 145, 1382, 830), radius=24,
                           fill=(255, 255, 255), outline=(225, 232, 238), width=2)
    for layer_index, zc in enumerate(layers):
        x0 = left + layer_index * (panel_w + panel_gap)
        x1 = x0 + panel_w
        draw.rounded_rectangle((x0, top - 44, x1, bottom + 34), radius=15,
                               fill=(250, 252, 253), outline=(229, 235, 240), width=1)
        fraction = 0.5 if max_z == min_z else (zc - min_z) / (max_z - min_z)
        draw.text((x0 + 16, top - 32), f"z slice {layer_index + 1}",
                  font=font(17, True), fill=(54, 76, 96))
        draw.text((x0 + 16, bottom + 5), f"z = {zc:.3g}", font=font(14),
                  fill=(89, 109, 127))
        layer_cells = groups[zc]
        lx = min(points[i][0] for ids, _ in layer_cells for i in ids)
        rx = max(points[i][0] for ids, _ in layer_cells for i in ids)
        by = min(points[i][1] for ids, _ in layer_cells for i in ids)
        ty = max(points[i][1] for ids, _ in layer_cells for i in ids)
        area = (x0 + 18, top, x1 - 18, bottom)
        scale = min((area[2] - area[0]) / (max_x - min_x),
                    (area[3] - area[1]) / (max_y - min_y))
        used_w, used_h = (max_x - min_x) * scale, (max_y - min_y) * scale
        ox = area[0] + ((area[2] - area[0]) - used_w) / 2
        oy = area[1] + ((area[3] - area[1]) - used_h) / 2
        for ids, value in layer_cells:
            face = horizontal_slice_polygon(points, ids)
            polygon = [(ox + (point[0] - min_x) * scale,
                        oy + (max_y - point[1]) * scale) for point in face]
            draw.polygon(polygon, fill=palette(value, scheme),
                         outline=(193, 207, 218))
    draw.text((78, 858), "Low density", font=font(15), fill=(89, 109, 127))
    bx, by, bw, bh = 202, 852, 300, 18
    for x in range(bw):
        draw.line((bx + x, by, bx + x, by + bh),
                  fill=palette(x / (bw - 1), scheme))
    draw.text((bx + bw + 14, by), "Solid", font=font(15), fill=(89, 109, 127))
    image.save(output, optimize=True)


def render_3d_voxel_volume(points, cells, title, subtitle, scheme, output,
                           minimum_density=0.08):
    """Render an isometric quarter-cutaway with filled hexahedral cell faces."""
    image = Image.new("RGB", (1440, 920), (246, 249, 251))
    draw = ImageDraw.Draw(image)
    draw_header(draw, title, subtitle + " · isometric whole-voxel cutaway")
    panel = (58, 145, 1382, 830)
    draw.rounded_rectangle(panel, radius=24, fill=(255, 255, 255),
                           outline=(225, 232, 238), width=2)
    faces = isometric_face_specs(
        points, cells, include_internal=True, cutaway=True,
        complete_voxels=True, minimum_density=minimum_density,
    )
    if not faces:
        raise ValueError("3D voxel renderer found no cells above density 0.08")

    def project(point):
        x, y, z = point
        return (math.sqrt(3.0) * 0.5 * (x - y),
                0.5 * (x + y) - math.sqrt(2.0 / 3.0) * z)

    projected = [project(point) for _, polygon, _ in faces for point in polygon]
    min_u = min(point[0] for point in projected)
    max_u = max(point[0] for point in projected)
    min_v = min(point[1] for point in projected)
    max_v = max(point[1] for point in projected)
    panel_width, panel_height = panel[2] - panel[0], panel[3] - panel[1]
    scale = min((panel_width - 120) / (max_u - min_u),
                (panel_height - 100) / (max_v - min_v))
    offset_x = panel[0] + 0.5 * (panel_width - (max_u - min_u) * scale)
    offset_y = panel[1] + 0.5 * (panel_height - (max_v - min_v) * scale)

    def screen(point):
        u, v = project(point)
        return (offset_x + (u - min_u) * scale,
                offset_y + (max_v - v) * scale)

    overlay = Image.new("RGBA", image.size, (0, 0, 0, 0))
    voxel_draw = ImageDraw.Draw(overlay, "RGBA")
    # The face-spec depth is computed for the (-x, -y, +z) camera. Painter's
    # order leaves the near voxel faces on top while the cut reveals interior.
    for depth, polygon, value in sorted(faces, key=lambda item: item[0]):
        if len(polygon) < 3:
            continue
        p0, p1, p2 = polygon[:3]
        a = tuple(p1[i] - p0[i] for i in range(3))
        b = tuple(p2[i] - p0[i] for i in range(3))
        normal_z = a[0] * b[1] - a[1] * b[0]
        brightness = 1.0 if normal_z >= 0.0 else 0.72
        color = tuple(round(channel * brightness)
                      for channel in palette(value, scheme))
        screen_polygon = [screen(point) for point in polygon]
        voxel_draw.polygon(screen_polygon, fill=(*color, 185),
                           outline=(234, 241, 246, 42))
    image = Image.alpha_composite(image.convert("RGBA"), overlay).convert("RGB")
    draw = ImageDraw.Draw(image)
    draw.text((84, 858), "Low density", font=font(15), fill=(89, 109, 127))
    bx, by, bw, bh = 202, 852, 300, 18
    for x in range(bw):
        draw.line((bx + x, by, bx + x, by + bh),
                  fill=palette(x / (bw - 1), scheme))
    draw.text((bx + bw + 14, by), "Solid", font=font(15), fill=(89, 109, 127))
    draw.text((785, 858),
              f"Filled voxels · density ≥ {minimum_density:g} · quarter cut",
              font=font(15), fill=(89, 109, 127))
    image.save(output, optimize=True)


def render_3d_isometric(points, cells, title, subtitle, scheme, output):
    """Render hexahedral density cells with VTK's depth-buffered 3D camera."""
    try:
        import numpy as np
        import pyvista as pv
    except ImportError as error:
        raise RuntimeError(
            "3D gallery rendering requires PyVista; install "
            "docs/requirements-visualization.txt"
        ) from error

    connectivity = []
    density = []
    for ids, value in cells:
        if len(ids) != 8:
            raise ValueError("3D density rendering requires hexahedral cells")
        connectivity.extend((8, *(int(index) for index in ids)))
        density.append(float(value))
    grid = pv.UnstructuredGrid(
        np.asarray(connectivity, dtype=np.int64),
        np.full(len(cells), pv.CellType.HEXAHEDRON, dtype=np.uint8),
        np.asarray(points, dtype=float),
    )
    grid.cell_data["density"] = np.asarray(density, dtype=float)
    centers = grid.cell_centers().points
    xmin, xmax, ymin, ymax, _, _ = grid.bounds
    keep = grid.cell_data["density"] >= 0.08
    keep &= ~((centers[:, 0] < 0.5 * (xmin + xmax)) &
              (centers[:, 1] < 0.5 * (ymin + ymax)))
    if not np.any(keep):
        keep = grid.cell_data["density"] >= 0.08
    if not np.any(keep):
        raise ValueError("3D renderer found no density cells above 0.08")
    surface = grid.extract_cells(keep).extract_surface(
        algorithm="dataset_surface"
    ).compute_normals(auto_orient_normals=True, consistent_normals=True)

    colors = [
        "#" + "".join(f"{channel:02x}" for channel in palette(i / 255, scheme))
        for i in range(256)
    ]
    plotter = pv.Plotter(off_screen=True, window_size=(1324, 685))
    plotter.set_background("white")
    plotter.add_mesh(
        surface,
        scalars="density",
        cmap=colors,
        clim=(0.0, 1.0),
        opacity=0.93,
        show_edges=False,
        show_scalar_bar=False,
        smooth_shading=False,
        ambient=0.25,
        diffuse=0.74,
        specular=0.15,
        specular_power=18,
    )
    plotter.view_isometric()
    plotter.camera.parallel_projection = True
    plotter.camera.zoom(1.1)
    plotter.enable_anti_aliasing("ssaa")
    pixels = plotter.screenshot(return_img=True)
    plotter.close()

    image = Image.new("RGB", (1440, 920), (246, 249, 251))
    draw = ImageDraw.Draw(image)
    draw_header(draw, title, subtitle + " · PyVista/VTK isometric cutaway")
    draw.rounded_rectangle((58, 145, 1382, 830), radius=24,
                           fill=(255, 255, 255), outline=(225, 232, 238), width=2)
    panel = Image.fromarray(pixels[:, :, :3])
    image.paste(panel, (59, 146))
    draw = ImageDraw.Draw(image)
    draw.rounded_rectangle((58, 145, 1382, 830), radius=24,
                           outline=(225, 232, 238), width=2)
    draw.text((86, 858), "Density", font=font(15, True), fill=(54, 76, 96))
    bx, by, bw, bh = 180, 852, 340, 18
    for x in range(bw):
        draw.line((bx + x, by, bx + x, by + bh),
                  fill=palette(x / (bw - 1), scheme))
    draw.text((bx, by + 24), "0 · low", font=font(15), fill=(89, 109, 127))
    draw.text((bx + bw - 79, by + 24), "solid · 1", font=font(15),
              fill=(89, 109, 127))
    draw.text((875, 858), "Cells below density 0.08 hidden · cut opens two faces",
              font=font(15), fill=(89, 109, 127))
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
    plotter.set_background("white")
    plotter.add_mesh(
        mesh,
        color="#2b6e9b",
        opacity=1.0,
        show_edges=False,
        smooth_shading=True,
        ambient=0.28,
        diffuse=0.7,
        specular=0.25,
        specular_power=24,
    )
    plotter.view_isometric()
    plotter.camera.parallel_projection = True
    plotter.camera.zoom(1.1)
    plotter.enable_anti_aliasing("ssaa")
    pixels = plotter.screenshot(return_img=True)
    plotter.close()

    image = Image.new("RGB", (1440, 920), (246, 249, 251))
    draw = ImageDraw.Draw(image)
    draw_header(draw, title, subtitle + " · STL · PyVista/VTK isometric view")
    draw.rounded_rectangle((58, 145, 1382, 830), radius=24,
                           fill=(255, 255, 255), outline=(225, 232, 238), width=2)
    image.paste(Image.fromarray(pixels[:, :, :3]), (59, 146))
    draw = ImageDraw.Draw(image)
    draw.rounded_rectangle((58, 145, 1382, 830), radius=24,
                           outline=(225, 232, 238), width=2)
    draw.text((86, 858), "Realized solid", font=font(15, True), fill=(54, 76, 96))
    draw.text((875, 858), subtitle, font=font(15), fill=(89, 109, 127))
    image.save(output, optimize=True)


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
        "--reference-run-dir",
        type=Path,
        default=Path("build/stage2-scale-runs/ref-16x16x32-15iter-center-patch-001"),
    )
    parser.add_argument(
        "--large-run-dir",
        type=Path,
        default=Path(
            "build/stage2-scale-runs/largecpu-64x32x32-center-patch-20iter-001/"
            "largecpu-64x32x32-center-patch-20iter-001"
        ),
    )
    parser.add_argument(
        "--mvp-run-dir",
        type=Path,
        default=Path("build/stage1-center20-cpu"),
    )
    parser.add_argument(
        "--heat-realization-run-dir",
        type=Path,
        default=Path("build/heat-volume-to-sink-3d-realization-run"),
    )
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    data_output = args.output / "data"
    data_output.mkdir(parents=True, exist_ok=True)
    results = []
    run_paths = {}
    for name, label, physics, dimension in CASES:
        prefix = args.runs_root / name / name
        resolved = json.loads(Path(str(prefix) + ".resolved.json").read_text())
        points, cells = load_vtu(Path(str(prefix) + ".vtu"))
        image_path = args.output / f"{name}.png"
        title = f"{label} · {dimension}D"
        subtitle = (f"MMA · matrix-free CG-Jacobi · {resolved['mesh']['nx']} × "
                    f"{resolved['mesh']['ny']}" +
                    (f" × {resolved['mesh']['nz']}" if dimension == 3 else "") +
                    " cells")
        if dimension == 2:
            render_2d(points, cells, title, subtitle,
                      "heat" if physics.startswith("Heat") else "elasticity", image_path)
        else:
            render_3d_isometric(points, cells, title, subtitle,
                                "heat" if physics.startswith("Heat") else "elasticity", image_path)
        history = read_history(Path(str(prefix) + ".csv"))
        history_path = Path(str(prefix) + ".csv")
        resolved_path = Path(str(prefix) + ".resolved.json")
        shutil.copy2(history_path, data_output / f"{name}-history.csv")
        shutil.copy2(resolved_path, data_output / f"{name}.resolved.json")
        objective = "objective" if "objective" in history[0] else "compliance"
        first, final = float(history[0][objective]), float(history[-1][objective])
        results.append({
            "name": name,
            "title": label,
            "physics": physics,
            "dimension": dimension,
            "optimizer": resolved["optimizer"],
            "linear_solver": resolved["linear_solver"],
            "operator_representation": resolved["operator_representation"],
            "backend": resolved["backend"],
            "mesh": resolved["mesh"],
            "iterations": int(history[-1]["iteration"]),
            "initial_objective": first,
            "final_objective": final,
            "objective_reduction_percent": 100.0 * (first - final) / first,
            "final_volume_fraction": float(history[-1]["volume_fraction"]),
            "image": f"assets/{name}.png",
            "history_csv": f"assets/data/{name}-history.csv",
            "resolved_config": f"assets/data/{name}.resolved.json",
        })
        run_paths[name] = prefix
    render_convergence(run_paths, args.output / "convergence.png")
    reference_vtu = args.reference_run_dir / "elasticity-cantilever-16x16x32-15iter.vtu"
    if reference_vtu.exists():
        points, cells = load_vtu(reference_vtu)
        render_3d_isometric(
            points,
            cells,
            "Refined 3D elastic cantilever",
            "16 × 16 × 32 · 15 iterations · centered load patch",
            "elasticity",
            args.output / "elasticity-cantilever-16x16x32-center-load.png",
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
    heat_realization_prefix = (
        args.heat_realization_run_dir / "heat-volume-to-sink-3d-realization"
    )
    heat_realization_vtu = Path(str(heat_realization_prefix) + ".vtu")
    heat_realization_resolved = Path(
        str(heat_realization_prefix) + ".resolved.json"
    )
    if heat_realization_vtu.exists() and heat_realization_resolved.exists():
        resolved = json.loads(heat_realization_resolved.read_text())
        points, cells = load_vtu(heat_realization_vtu)
        mesh = resolved["mesh"]
        render_3d_voxel_volume(
            points,
            cells,
            "3D heat volume-to-sink design",
            f"{mesh['nx']} × {mesh['ny']} × {mesh['nz']} · "
            f"{resolved['optimization']['iterations']} optimization iterations · "
            f"threshold {resolved['realization']['threshold']}",
            "thermal",
            args.output / "heat-volume-to-sink-3d-realization.png",
            minimum_density=resolved["realization"]["threshold"],
        )
    large_prefix = args.large_run_dir / "elasticity-cantilever-64x32x32-largecpu"
    large_vtu = Path(str(large_prefix) + ".vtu")
    if large_vtu.exists():
        points, cells = load_vtu(large_vtu)
        render_3d_voxel_volume(
            points,
            cells,
            "Large CPU · 3D elasticity cantilever",
            "64 × 32 × 32 · 20 iterations · assembled/matrix-free comparison",
            "elasticity",
            args.output / "elasticity-cantilever-64x32x32-largecpu.png",
            minimum_density=0.08,
        )
    (args.output / "results.json").write_text(
        json.dumps(results, indent=2) + "\n", encoding="utf-8"
    )


if __name__ == "__main__":
    main()
