#!/usr/bin/env python3
"""Render an opaque isometric PNG thumbnail directly from an ASCII STL surface."""
import argparse
import math
import struct
import zlib
from array import array
from pathlib import Path


def parse_ascii_stl(path):
    facets = []
    normal = None
    vertices = []
    for line in Path(path).read_text(encoding='ascii').splitlines():
        fields = line.split()
        if len(fields) == 5 and fields[:2] == ['facet', 'normal']:
            normal = tuple(map(float, fields[2:]))
        elif len(fields) == 4 and fields[0] == 'vertex':
            vertices.append(tuple(map(float, fields[1:])))
        elif fields and fields[0] == 'endfacet':
            if normal is not None and len(vertices) == 3:
                facets.append((normal, tuple(vertices)))
            normal = None
            vertices = []
    if not facets:
        raise ValueError('STL has no ASCII triangle facets')
    return facets


def png_chunk(tag, payload):
    body = tag + payload
    return struct.pack('!I', len(payload)) + body + struct.pack('!I', zlib.crc32(body) & 0xffffffff)


def write_png(path, width, height, rgb):
    raw = b''.join(b'\x00' + rgb[y * width * 3:(y + 1) * width * 3]
                   for y in range(height))
    data = (b'\x89PNG\r\n\x1a\n' +
            png_chunk(b'IHDR', struct.pack('!2I5B', width, height, 8, 2, 0, 0, 0)) +
            png_chunk(b'IDAT', zlib.compress(raw, 8)) + png_chunk(b'IEND', b''))
    Path(path).write_bytes(data)


def render(input_path, output_path, width, height):
    facets = parse_ascii_stl(input_path)
    inv_sqrt2 = 1 / math.sqrt(2)
    inv_sqrt3 = 1 / math.sqrt(3)
    right = (inv_sqrt2, inv_sqrt2, 0.0)
    up = (-1 / math.sqrt(6), 1 / math.sqrt(6), 2 / math.sqrt(6))
    toward_camera = (inv_sqrt3, -inv_sqrt3, inv_sqrt3)
    visible = []
    projected = []
    for normal, vertices in facets:
        facing = sum(normal[i] * toward_camera[i] for i in range(3))
        if facing <= 1e-10:
            continue
        tri = []
        for v in vertices:
            tri.append((sum(v[i] * right[i] for i in range(3)),
                        sum(v[i] * up[i] for i in range(3)),
                        sum(v[i] * toward_camera[i] for i in range(3))))
        projected.append((tri, normal))
        visible.extend((p[0], p[1]) for p in tri)
    if not projected:
        raise ValueError('STL has no outward-facing facets in the chosen isometric view')
    min_x = min(p[0] for p in visible)
    max_x = max(p[0] for p in visible)
    min_y = min(p[1] for p in visible)
    max_y = max(p[1] for p in visible)
    pad = max(12, int(min(width, height) * 0.07))
    scale = min((width - 2 * pad) / (max_x - min_x),
                (height - 2 * pad) / (max_y - min_y))
    triangles = []
    for tri, normal in projected:
        pts = [(pad + (p[0] - min_x) * scale,
                height - pad - (p[1] - min_y) * scale,
                p[2]) for p in tri]
        light = (0.35, -0.45, 0.82)
        light_norm = math.sqrt(sum(x * x for x in light))
        shade = 0.44 + 0.56 * max(0.0, sum(normal[i] * light[i] for i in range(3)) / light_norm)
        color = (int(32 + 55 * shade), int(87 + 100 * shade), int(132 + 110 * shade))
        triangles.append((pts, color))
    bg = (244, 247, 251)
    pixels = bytearray(bytes(bg) * (width * height))
    zbuf = array('f', [-math.inf]) * (width * height)
    for pts, color in triangles:
        (x0, y0, z0), (x1, y1, z1), (x2, y2, z2) = pts
        area = (x1 - x0) * (y2 - y0) - (y1 - y0) * (x2 - x0)
        if abs(area) < 1e-8:
            continue
        ix0 = max(0, int(math.floor(min(x0, x1, x2))))
        ix1 = min(width - 1, int(math.ceil(max(x0, x1, x2))))
        iy0 = max(0, int(math.floor(min(y0, y1, y2))))
        iy1 = min(height - 1, int(math.ceil(max(y0, y1, y2))))
        inv_area = 1.0 / area
        for y in range(iy0, iy1 + 1):
            py = y + 0.5
            row = y * width
            for x in range(ix0, ix1 + 1):
                px = x + 0.5
                w0 = ((x1 - px) * (y2 - py) - (y1 - py) * (x2 - px)) * inv_area
                w1 = ((x2 - px) * (y0 - py) - (y2 - py) * (x0 - px)) * inv_area
                w2 = 1.0 - w0 - w1
                if w0 >= -1e-7 and w1 >= -1e-7 and w2 >= -1e-7:
                    depth = w0 * z0 + w1 * z1 + w2 * z2
                    index = row + x
                    if depth > zbuf[index]:
                        zbuf[index] = depth
                        offset = 3 * index
                        pixels[offset:offset + 3] = bytes(color)
    write_png(output_path, width, height, pixels)
    print(f'Rendered {len(projected)} visible STL facets to {output_path}')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stl')
    parser.add_argument('png')
    parser.add_argument('--size', default='1200x720')
    args = parser.parse_args()
    width, height = map(int, args.size.lower().split('x'))
    render(args.stl, args.png, width, height)


if __name__ == '__main__':
    main()
