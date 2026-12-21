"""Convert a validated ASCII STL shell into a faceted STEP solid using OCP.

The input mesh is always retained. The STEP file is published only after
sewing, validity, self-interference, volume and STEP round-trip checks.
"""
import argparse
import json
import math
import os
from pathlib import Path
import tempfile

from extrude import read_ascii_stl, validate_closed_surface
from voxel_surface import _validate_vertex_manifold


def _check_tags(shape, tags, factor, tolerance, *, writer=None, reader=None):
    """Name or verify whole planar STEP faces inside physical rectangles."""
    from OCP.BRep import BRep_Tool
    from OCP.BRepGProp import BRepGProp
    from OCP.GProp import GProp_GProps
    from OCP.STEPConstruct import STEPConstruct
    from OCP.StepShape import StepShape_AdvancedFace
    from OCP.TCollection import TCollection_HAsciiString
    from OCP.TopAbs import TopAbs_FACE, TopAbs_VERTEX
    from OCP.TopExp import TopExp_Explorer
    from OCP.TopoDS import TopoDS

    if not isinstance(tags, dict) or not tags:
        raise ValueError("expected named rectangular tags")
    bounds = {}
    for name, box in tags.items():
        if (not isinstance(name, str) or not name or not name.isascii() or
                not all(c.isalnum() or c in "_-" for c in name)):
            raise ValueError("invalid STEP tag name")
        if (len(box) != 3 or any(len(pair) != 2 or not all(map(math.isfinite, pair))
                                 or pair[0] > pair[1] for pair in box)
                or sum(a == b for a, b in box) != 1):
            raise ValueError("expected a nonempty axis-aligned planar rectangle")
        bounds[name] = math.prod(b-a for a, b in box if a != b)
    totals = {name: dict(faces=0, area=0.) for name in tags}
    explorer = TopExp_Explorer(shape, TopAbs_FACE)
    while explorer.More():
        face = explorer.Current()
        explorer.Next()
        vertices = TopExp_Explorer(face, TopAbs_VERTEX)
        points = []
        while vertices.More():
            point = BRep_Tool.Pnt_s(TopoDS.Vertex(vertices.Current()))
            points.append(tuple(v/factor for v in point.Coord()))
            vertices.Next()
        matches = [name for name, box in tags.items() if points and all(
            lo-tolerance <= x <= hi+tolerance for p in points for x, (lo, hi) in zip(p, box))]
        if len(matches) > 1:
            raise ValueError("overlapping STEP tags")
        if reader is not None:
            entity = reader.WS().TransferReader().EntityFromShapeResult(face, 1)
            if not isinstance(entity, StepShape_AdvancedFace):
                raise ValueError("STEP face could not be recovered")
            if entity.Name().ToCString() != (matches[0] if matches else ""):
                raise ValueError("STEP face tag read-back mismatch")
        if not matches:
            continue
        name = matches[0]
        if writer is not None:
            entity = STEPConstruct.FindEntity_s(writer.WS().TransferWriter().FinderProcess(), face)
            if not isinstance(entity, StepShape_AdvancedFace):
                raise ValueError("STEP face could not be named")
            entity.SetName(TCollection_HAsciiString(name))
        properties = GProp_GProps()
        BRepGProp.SurfaceProperties_s(face, properties)
        totals[name]["area"] += properties.Mass()/factor**2
        totals[name]["faces"] += 1
    for name, expected in bounds.items():
        if not math.isclose(totals[name]["area"], expected, rel_tol=1e-7, abs_tol=tolerance**2):
            raise ValueError(f"STEP tag area mismatch for {name}")
    return totals


def export_step(source, destination, *, units, tolerance=1e-7, max_triangles=10000, tags=None):
    source, destination = Path(source), Path(destination)
    if units not in ("m", "mm"):
        raise ValueError("input units must be m or mm")
    factor = 1000. if units == "m" else 1.
    if not math.isfinite(tolerance) or tolerance <= 0 or max_triangles < 1:
        raise ValueError("positive finite tolerance and triangle limit required")
    if destination.exists():
        raise ValueError("destination already exists")
    if source.stat().st_size > 64 * 1024**2:
        raise ValueError("ASCII STL exceeds the 64 MiB input limit")
    surface = read_ascii_stl(source)
    if len(surface.triangles) > max_triangles:
        raise ValueError("triangle count exceeds the configured limit")
    volume = validate_closed_surface(surface)
    _validate_vertex_manifold(surface)

    # Import only when conversion is requested. The normal mesh workflow has
    # no CAD dependency.
    from OCP.BRepAlgoAPI import BRepAlgoAPI_Check
    from OCP.BRepBuilderAPI import (BRepBuilderAPI_MakeFace, BRepBuilderAPI_MakePolygon,
                                   BRepBuilderAPI_MakeSolid, BRepBuilderAPI_Sewing)
    from OCP.BRepCheck import BRepCheck_Analyzer
    from OCP.BRepGProp import BRepGProp
    from OCP.BRepLib import BRepLib
    from OCP.GProp import GProp_GProps
    from OCP.gp import gp_Pnt
    from OCP.IFSelect import IFSelect_RetDone
    from OCP.STEPControl import STEPControl_AsIs, STEPControl_Reader, STEPControl_Writer
    from OCP.TopAbs import TopAbs_SHELL, TopAbs_SOLID
    from OCP.TopExp import TopExp_Explorer
    from OCP.TopoDS import TopoDS

    sew = BRepBuilderAPI_Sewing(tolerance * factor)
    for triangle in surface.triangles:
        polygon = BRepBuilderAPI_MakePolygon()
        for index in triangle:
            polygon.Add(gp_Pnt(*(coordinate * factor for coordinate in surface.vertices[index])))
        polygon.Close()
        face = BRepBuilderAPI_MakeFace(polygon.Wire())
        if not face.IsDone():
            raise ValueError("could not construct a planar triangle face")
        sew.Add(face.Face())
    sew.Perform()
    shell = sew.SewedShape()
    if sew.NbFreeEdges() or sew.NbMultipleEdges() or shell.ShapeType() != TopAbs_SHELL:
        raise ValueError("mesh must sew into one closed shell")
    maker = BRepBuilderAPI_MakeSolid(TopoDS.Shell(shell))
    if not maker.IsDone():
        raise ValueError("could not construct a solid")
    solid = maker.Solid()
    if not BRepLib.OrientClosedSolid_s(solid):
        raise ValueError("could not orient the solid")

    def checked_volume(shape):
        if not BRepCheck_Analyzer(shape).IsValid() or not BRepAlgoAPI_Check(shape, True, True).IsValid():
            raise ValueError("CAD shape has invalid topology or self-interference")
        solids = TopExp_Explorer(shape, TopAbs_SOLID)
        count = 0
        while solids.More():
            count += 1
            solids.Next()
        if count != 1:
            raise ValueError("CAD output must contain exactly one solid")
        properties = GProp_GProps()
        BRepGProp.VolumeProperties_s(shape, properties)
        result = properties.Mass() / factor**3
        if not math.isclose(result, volume, rel_tol=1e-7, abs_tol=1e-12):
            raise ValueError(f"CAD volume {result} differs from mesh volume {volume}")
        return result

    cad_volume = checked_volume(solid)
    destination.parent.mkdir(parents=True, exist_ok=True)
    fd, temporary = tempfile.mkstemp(suffix=".step", dir=destination.parent)
    os.close(fd)
    try:
        writer = STEPControl_Writer()
        if writer.Transfer(solid, STEPControl_AsIs) != IFSelect_RetDone:
            raise ValueError("STEP transfer failed")
        if tags is not None:
            tagged = _check_tags(solid, tags, factor, tolerance, writer=writer)
        if writer.Write(temporary) != IFSelect_RetDone:
            raise ValueError("STEP write failed")
        reader = STEPControl_Reader()
        if reader.ReadFile(temporary) != IFSelect_RetDone or reader.TransferRoots() < 1:
            raise ValueError("STEP read-back failed")
        roundtrip_volume = checked_volume(reader.OneShape())
        if tags is not None:
            recovered = _check_tags(reader.OneShape(), tags, factor, tolerance, reader=reader)
            if any(tagged[name]["faces"] != item["faces"] for name, item in recovered.items()):
                raise ValueError("STEP face counts changed")
        os.replace(temporary, destination)
    finally:
        if os.path.exists(temporary):
            os.unlink(temporary)
    report = dict(triangles=len(surface.triangles), mesh_volume=volume,
                cad_volume=cad_volume, roundtrip_volume=roundtrip_volume,
                tolerance=tolerance, input_units=units, step_units="mm",
                representation="faceted planar solid")
    if tags is not None:
        report.update(tag_rectangles=tags, roundtrip_tags=recovered)
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("destination", type=Path)
    parser.add_argument("--units", choices=("m", "mm"), required=True,
                        help="length units of the input coordinates")
    parser.add_argument("--tolerance", type=float, default=1e-7,
                        help="sewing tolerance in input units")
    parser.add_argument("--max-triangles", type=int, default=10000)
    parser.add_argument("--tags", type=Path, help="JSON mapping face names to x, y, z intervals in input units")
    parser.add_argument("--report", type=Path, help="write the validation report as JSON")
    args = parser.parse_args()
    try:
        if args.report and (args.report.exists() or args.report.resolve() in
                            (args.source.resolve(), args.destination.resolve())):
            raise ValueError("report path must be a new file distinct from the mesh and STEP")
        report = export_step(args.source, args.destination, units=args.units, tolerance=args.tolerance,
                             max_triangles=args.max_triangles,
                             tags=json.loads(args.tags.read_text()) if args.tags else None)
        if args.report:
            args.report.write_text(json.dumps(report, indent=2) + "\n")
        print(json.dumps(report, indent=2))
    except Exception as error:
        parser.exit(1, f"STEP conversion failed, input mesh retained: {error}\n")


if __name__ == "__main__":
    main()
