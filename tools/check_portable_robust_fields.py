#!/usr/bin/env python3
"""Check the three exported portable robust density fields."""
import argparse
import base64
import json
import math
from pathlib import Path
import struct
import xml.etree.ElementTree as ET
import zlib


def values(array):
    if array.get("format") != "binary":
        raise ValueError("expected binary VTU data")
    text = "".join((array.text or "").split())
    blocks = struct.unpack_from("<I", base64.b64decode(text[:8]))[0]
    header_chars = 4 * (((3 + blocks) * 4 + 2) // 3)
    header = base64.b64decode(text[:header_chars])
    words = struct.unpack(f"<{3+blocks}I", header)
    compressed = base64.b64decode(text[header_chars:])
    raw = bytearray()
    offset = 0
    for size in words[3:]:
        raw.extend(zlib.decompress(compressed[offset:offset+size]))
        offset += size
    fmt = {"Float32": "f", "Float64": "d"}[array.attrib["type"]]
    return struct.unpack(f"<{len(raw)//struct.calcsize(fmt)}{fmt}", raw)


def check(path, allow_slack=False):
    root = ET.parse(path).getroot()
    if root.get("byte_order") != "LittleEndian" or root.get("compressor") != "vtkZLibDataCompressor":
        raise ValueError("unsupported VTU encoding")
    arrays = {a.get("Name"): a for a in root.findall(".//PointData/DataArray")}
    arrays.update({a.get("Name"): a for a in root.findall(".//CellData/DataArray")})
    eroded, nominal, dilated = (values(arrays[name]) for name in
                                ("density", "density_nominal", "density_dilated"))
    if not eroded or not len(eroded) == len(nominal) == len(dilated):
        raise ValueError("incomplete robust fields")
    for e, n, d in zip(eroded, nominal, dilated):
        if not all(map(math.isfinite, (e, n, d))) or not -2e-6 <= e <= n+2e-6 or not n <= d+2e-6 or d > 1+2e-6:
            raise ValueError("robust density ordering failed")
    volume = math.fsum(dilated)/len(dilated)
    if volume > .4+2e-6 or (not allow_slack and abs(volume-.4) > 2e-6):
        raise ValueError(f"dilated volume {volume} violates target")
    return {"samples": len(eroded), "dilated_volume": volume}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--allow-slack", action="store_true", help="check an inequality volume bound")
    args = parser.parse_args()
    files = sorted(args.root.glob("*-fields/*.vtu"))
    if len(files) != 8:
        raise SystemExit("expected eight Serial/CUDA field files")
    print(json.dumps({str(p.relative_to(args.root)): check(p, args.allow_slack) for p in files}, indent=2))


if __name__ == "__main__":
    main()
