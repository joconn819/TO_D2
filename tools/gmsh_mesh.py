"""Inspect Gmsh ASCII 2.x/4.x meshes and their physical groups.

This is an input-validation foundation only. It does not import the mesh into
the finite-element solver or claim that optimization on imported cells works.
"""

from __future__ import annotations

from collections import Counter
from dataclasses import dataclass
import math
from pathlib import Path
import re


class GmshMeshError(ValueError):
    """Raised when a Gmsh file cannot be interpreted safely."""


ELEMENTS = {
    1: (1, 2, "line2"),
    2: (2, 3, "triangle3"),
    3: (2, 4, "quadrilateral4"),
    4: (3, 4, "tetrahedron4"),
    5: (3, 8, "hexahedron8"),
    6: (3, 6, "prism6"),
    7: (3, 5, "pyramid5"),
    8: (1, 3, "line3"),
    9: (2, 6, "triangle6"),
    10: (2, 9, "quadrilateral9"),
    11: (3, 10, "tetrahedron10"),
    12: (3, 27, "hexahedron27"),
    13: (3, 18, "prism18"),
    14: (3, 14, "pyramid14"),
    15: (0, 1, "point1"),
    16: (2, 8, "quadrilateral8"),
    17: (3, 20, "hexahedron20"),
    18: (3, 15, "prism15"),
    19: (3, 13, "pyramid13"),
}
CORNER_NODE_COUNTS = {2: 3, 3: 4, 4: 4, 5: 8, 6: 6, 7: 5,
                      9: 3, 10: 4, 11: 4, 12: 8, 13: 6, 14: 5,
                      16: 4, 17: 8, 18: 6, 19: 5}
DEFAULT_MAX_FILE_BYTES = 128 * 1024 * 1024


@dataclass(frozen=True)
class ElementRecord:
    element_type: int
    physical_tags: tuple[int, ...]
    entity_tag: int
    node_tags: tuple[int, ...]

    @property
    def physical_tag(self) -> int:
        return self.physical_tags[0] if self.physical_tags else 0


def _sections(lines: list[str]) -> dict[str, list[str]]:
    result: dict[str, list[str]] = {}
    i = 0
    while i < len(lines):
        line = lines[i].strip()
        if not line.startswith("$") or line.startswith("$End"):
            i += 1
            continue
        name = line[1:]
        end = f"$End{name}"
        try:
            j = lines.index(end, i + 1)
        except ValueError as exc:
            raise GmshMeshError(f"missing {end} section terminator") from exc
        if name in result:
            raise GmshMeshError(f"duplicate ${name} section")
        result[name] = lines[i + 1:j]
        i = j + 1
    return result


def _integers(tokens: list[str], expected: int, what: str) -> list[int]:
    if len(tokens) != expected:
        raise GmshMeshError(f"{what} expected {expected} values, found {len(tokens)}")
    try:
        return [int(token) for token in tokens]
    except ValueError as exc:
        raise GmshMeshError(f"{what} contains a non-integer value") from exc


def _physical_names(section: list[str]) -> dict[tuple[int, int], str]:
    if not section:
        raise GmshMeshError("$PhysicalNames section is empty")
    count = int(section[0].strip())
    if len(section[1:]) != count:
        raise GmshMeshError("$PhysicalNames count does not match its records")
    result: dict[tuple[int, int], str] = {}
    names: set[tuple[int, str]] = set()
    for line in section[1:]:
        match = re.fullmatch(r"\s*(\d+)\s+(\d+)\s+\"(.*)\"\s*", line)
        if not match:
            raise GmshMeshError(f"invalid physical-name record: {line!r}")
        dimension, tag = int(match.group(1)), int(match.group(2))
        name = match.group(3)
        key = (dimension, tag)
        if (dimension < 0 or dimension > 3 or tag <= 0 or not name or
                key in result or (dimension, name) in names):
            raise GmshMeshError("physical names must be non-empty and unique per dimension")
        result[key] = name
        names.add((dimension, name))
    return result


def _parse_v2(sections: dict[str, list[str]], physical_names: dict[tuple[int, int], str]):
    node_section = sections.get("Nodes")
    element_section = sections.get("Elements")
    if node_section is None or element_section is None:
        raise GmshMeshError("Gmsh mesh requires $Nodes and $Elements sections")
    node_count = int(node_section[0].strip())
    if len(node_section[1:]) != node_count:
        raise GmshMeshError("$Nodes count does not match its records")
    nodes: dict[int, tuple[float, float, float]] = {}
    for line in node_section[1:]:
        values = line.split()
        if len(values) != 4:
            raise GmshMeshError("each Gmsh 2.x node must contain tag and x/y/z coordinates")
        try:
            tag = int(values[0])
            xyz = [float(v) for v in values[1:]]
        except ValueError as exc:
            raise GmshMeshError("invalid Gmsh node record") from exc
        if tag <= 0 or tag in nodes or not all(math.isfinite(v) for v in xyz):
            raise GmshMeshError("node tags must be positive/unique and coordinates finite")
        nodes[tag] = tuple(xyz)

    count = int(element_section[0].strip())
    if len(element_section[1:]) != count:
        raise GmshMeshError("$Elements count does not match its records")
    elements: list[ElementRecord] = []
    for line in element_section[1:]:
        values = line.split()
        if len(values) < 3:
            raise GmshMeshError("invalid Gmsh 2.x element record")
        try:
            _element_tag, element_type, num_tags = map(int, values[:3])
        except ValueError as exc:
            raise GmshMeshError("invalid element tag/type metadata") from exc
        if element_type not in ELEMENTS:
            raise GmshMeshError(f"unsupported Gmsh element type {element_type}")
        dimension, node_count_for_type, _ = ELEMENTS[element_type]
        if num_tags < 0 or len(values) != 3 + num_tags + node_count_for_type:
            raise GmshMeshError("Gmsh 2.x element record has the wrong number of tags/nodes")
        tags = [int(v) for v in values[3:3 + num_tags]]
        node_tags = tuple(int(v) for v in values[3 + num_tags:])
        if not set(node_tags).issubset(nodes):
            raise GmshMeshError("element references an unknown node")
        physical_tag = tags[0] if tags else 0
        entity_tag = tags[1] if len(tags) > 1 else 0
        if physical_tag and (dimension, physical_tag) not in physical_names:
            raise GmshMeshError(
                f"element references unnamed physical group ({dimension}, {physical_tag})")
        elements.append(ElementRecord(
            element_type, (physical_tag,) if physical_tag else (), entity_tag,
            node_tags))
    return nodes, elements


def _parse_v4(sections: dict[str, list[str]], physical_names: dict[tuple[int, int], str]):
    entities_section = sections.get("Entities")
    node_section = sections.get("Nodes")
    element_section = sections.get("Elements")
    if entities_section is None or node_section is None or element_section is None:
        raise GmshMeshError("Gmsh 4.x mesh requires $Entities, $Nodes, and $Elements")
    entity_physical: dict[tuple[int, int], tuple[int, ...]] = {}
    entity_counts = _integers(entities_section[0].split(), 4, "$Entities header")
    cursor = 1
    for dimension, entity_count in enumerate(entity_counts):
        for _ in range(entity_count):
            if cursor >= len(entities_section):
                raise GmshMeshError("$Entities has fewer records than declared")
            values = entities_section[cursor].split()
            cursor += 1
            coordinate_values = 3 if dimension == 0 else 6
            fixed = 1 + coordinate_values
            if len(values) < fixed + 1:
                raise GmshMeshError("invalid $Entities record")
            entity_tag = int(values[0])
            n_physical = int(values[fixed])
            physical_tags = [int(v) for v in values[fixed + 1:fixed + 1 + n_physical]]
            if len(physical_tags) != n_physical:
                raise GmshMeshError("invalid physical-tag list in $Entities")
            if physical_tags:
                for physical_tag in physical_tags:
                    if (dimension, physical_tag) not in physical_names:
                        raise GmshMeshError(
                            f"entity references unnamed physical group ({dimension}, {physical_tag})")
                entity_physical[(dimension, entity_tag)] = tuple(physical_tags)
    if cursor != len(entities_section):
        raise GmshMeshError("$Entities contains extra records")

    node_tokens = " ".join(node_section).split()
    if len(node_tokens) < 4:
        raise GmshMeshError("invalid $Nodes header")
    block_count, total_nodes, _min_tag, _max_tag = _integers(node_tokens[:4], 4, "$Nodes header")
    cursor = 4
    nodes: dict[int, tuple[float, float, float]] = {}
    for _ in range(block_count):
        if cursor + 4 > len(node_tokens):
            raise GmshMeshError("truncated $Nodes block header")
        entity_dim, _entity_tag, parametric, block_nodes = _integers(
            node_tokens[cursor:cursor + 4], 4, "$Nodes block header")
        cursor += 4
        tags = _integers(node_tokens[cursor:cursor + block_nodes], block_nodes, "$Nodes tags")
        cursor += block_nodes
        extra_coordinates = entity_dim if parametric else 0
        coordinate_tokens = node_tokens[cursor:cursor + block_nodes * (3 + extra_coordinates)]
        if len(coordinate_tokens) != block_nodes * (3 + extra_coordinates):
            raise GmshMeshError("truncated $Nodes coordinate block")
        cursor += len(coordinate_tokens)
        if any(tag <= 0 for tag in tags) or len(set(tags)) != len(tags):
            raise GmshMeshError("node tags must be positive and unique")
        if not all(math.isfinite(float(v)) for v in coordinate_tokens):
            raise GmshMeshError("node coordinates must be finite")
        stride = 3 + extra_coordinates
        for i, tag in enumerate(tags):
            if tag in nodes:
                raise GmshMeshError("node tags must be globally unique")
            xyz = tuple(float(v) for v in coordinate_tokens[i * stride:i * stride + 3])
            nodes[tag] = xyz
    if cursor != len(node_tokens) or len(nodes) != total_nodes:
        raise GmshMeshError("$Nodes total does not match its blocks")

    element_tokens = " ".join(element_section).split()
    if len(element_tokens) < 4:
        raise GmshMeshError("invalid $Elements header")
    block_count, total_elements, _min_tag, _max_tag = _integers(
        element_tokens[:4], 4, "$Elements header")
    cursor = 4
    elements: list[ElementRecord] = []
    for _ in range(block_count):
        if cursor + 4 > len(element_tokens):
            raise GmshMeshError("truncated $Elements block header")
        entity_dim, entity_tag, element_type, block_elements = _integers(
            element_tokens[cursor:cursor + 4], 4, "$Elements block header")
        cursor += 4
        if element_type not in ELEMENTS:
            raise GmshMeshError(f"unsupported Gmsh element type {element_type}")
        dimension, node_count_for_type, _ = ELEMENTS[element_type]
        if dimension != entity_dim:
            raise GmshMeshError("element dimension does not match its entity block")
        physical_tags = entity_physical.get((entity_dim, entity_tag), ())
        for _ in range(block_elements):
            record_size = 1 + node_count_for_type
            record = _integers(element_tokens[cursor:cursor + record_size], record_size,
                               "$Elements record")
            cursor += record_size
            node_tags = tuple(record[1:])
            if not set(node_tags).issubset(nodes):
                raise GmshMeshError("element references an unknown node")
            elements.append(ElementRecord(element_type, physical_tags, entity_tag,
                                          node_tags))
    if cursor != len(element_tokens) or len(elements) != total_elements:
        raise GmshMeshError("$Elements total does not match its blocks")
    return nodes, elements


def _read_gmsh_mesh(path: str | Path,
                    max_file_bytes: int = DEFAULT_MAX_FILE_BYTES):
    """Read supported ASCII Gmsh metadata and parsed nodes/elements."""
    path = Path(path)
    if type(max_file_bytes) is not int or max_file_bytes <= 0:
        raise GmshMeshError("max_file_bytes must be a positive integer")
    try:
        file_size = path.stat().st_size
        if file_size > max_file_bytes:
            raise GmshMeshError(
                f"mesh is {file_size} bytes, above the inspection limit "
                f"of {max_file_bytes} bytes")
        lines = path.read_text(encoding="utf-8").splitlines()
    except GmshMeshError:
        raise
    except OSError as exc:
        raise GmshMeshError(f"cannot read mesh {path}: {exc}") from exc
    sections = _sections(lines)
    format_section = sections.get("MeshFormat")
    if not format_section or len(format_section) != 1:
        raise GmshMeshError("missing or invalid $MeshFormat section")
    fields = format_section[0].split()
    if len(fields) != 3:
        raise GmshMeshError("invalid $MeshFormat record")
    try:
        version = float(fields[0])
        file_type = int(fields[1])
    except ValueError as exc:
        raise GmshMeshError("invalid mesh format version/file type") from exc
    if file_type != 0:
        raise GmshMeshError("only Gmsh ASCII meshes are supported by the inspector")
    if not (2.0 <= version < 3.0 or 4.0 <= version < 5.0):
        raise GmshMeshError(f"unsupported Gmsh version {version}")
    names_section = sections.get("PhysicalNames")
    if names_section is None:
        raise GmshMeshError("mesh must declare named physical groups")
    physical_names = _physical_names(names_section)
    nodes, elements = (_parse_v2(sections, physical_names) if version < 3.0
                       else _parse_v4(sections, physical_names))
    return fields[0], version, physical_names, nodes, elements


def _inspect_gmsh(path: str | Path,
                   expected_dimension: int | None = None,
                   required_groups: tuple[tuple[int, str], ...] = (),
                   max_file_bytes: int = DEFAULT_MAX_FILE_BYTES) -> dict:
    """Parse and summarize a Gmsh 2.x/4.x ASCII mesh with named physical groups."""
    if expected_dimension is not None and expected_dimension not in (2, 3):
        raise GmshMeshError("expected_dimension must be 2 or 3")
    if any(dim not in (0, 1, 2, 3) or not name
           for dim, name in required_groups):
        raise GmshMeshError("required physical groups need a dimension in 0..3 and a name")
    version_text, version, physical_names, nodes, elements = _read_gmsh_mesh(
        path, max_file_bytes)

    counts: Counter[tuple[int, int]] = Counter()
    type_counts: Counter[tuple[int, int]] = Counter()
    physical_element_counts: Counter[tuple[int, int]] = Counter()
    for element in elements:
        dimension, _node_count, type_name = ELEMENTS[element.element_type]
        if element.physical_tags:
            for physical_tag in element.physical_tags:
                counts[(dimension, physical_tag)] += 1
        else:
            counts[(dimension, 0)] += 1
        type_counts[(dimension, element.element_type)] += 1
        for physical_tag in element.physical_tags:
            physical_element_counts[(dimension, physical_tag)] += 1
    domain_dimensions = [dim for dim, _tag in counts if dim in (2, 3)]
    if not domain_dimensions:
        raise GmshMeshError("mesh must contain domain cells of exactly one dimension (2 or 3)")
    # A 3D mesh normally includes 2D boundary elements. The highest element
    # dimension is the volume/surface dimension; lower-dimensional records are
    # physical boundary groups.
    domain_dimension = max(domain_dimensions)
    if expected_dimension is not None and domain_dimension != expected_dimension:
        raise GmshMeshError(
            f"mesh domain dimension is {domain_dimension}, expected {expected_dimension}")
    if any(ELEMENTS[element.element_type][0] == domain_dimension and
           not element.physical_tags for element in elements):
        raise GmshMeshError("every domain cell must belong to a named physical group")
    domain_groups = [
        {"tag": tag, "name": name,
         "element_count": physical_element_counts[(domain_dimension, tag)]}
        for (dimension, tag), name in sorted(physical_names.items())
        if dimension == domain_dimension and physical_element_counts[(dimension, tag)] > 0
    ]
    if not domain_groups:
        raise GmshMeshError("domain cells must belong to a named physical group")
    domain_measure = 0.0
    for element in elements:
        dimension, _node_count, _type_name = ELEMENTS[element.element_type]
        if dimension != domain_dimension:
            continue
        corner_count = CORNER_NODE_COUNTS.get(element.element_type)
        if corner_count is None:
            raise GmshMeshError(
                f"cannot compute domain measure for element type {element.element_type}")
        points = [nodes[tag] for tag in element.node_tags[:corner_count]]
        if domain_dimension == 2:
            area = 0.0
            origin = points[0]
            for i in range(1, len(points) - 1):
                u = [points[i][axis] - origin[axis] for axis in range(3)]
                v = [points[i + 1][axis] - origin[axis] for axis in range(3)]
                cross = (u[1] * v[2] - u[2] * v[1],
                         u[2] * v[0] - u[0] * v[2],
                         u[0] * v[1] - u[1] * v[0])
                area += math.sqrt(sum(value * value for value in cross)) * 0.5
            domain_measure += area
        elif element.element_type in (4, 11):
            a, b, c, d = points[:4]
            u = [b[i] - a[i] for i in range(3)]
            v = [c[i] - a[i] for i in range(3)]
            w = [d[i] - a[i] for i in range(3)]
            determinant = (
                u[0] * (v[1] * w[2] - v[2] * w[1]) -
                u[1] * (v[0] * w[2] - v[2] * w[0]) +
                u[2] * (v[0] * w[1] - v[1] * w[0]))
            domain_measure += abs(determinant) / 6.0
        elif element.element_type in (5, 12, 17):
            signs = ((-1, -1, -1), (1, -1, -1), (1, 1, -1), (-1, 1, -1),
                     (-1, -1, 1), (1, -1, 1), (1, 1, 1), (-1, 1, 1))
            gauss = (-1.0 / math.sqrt(3.0), 1.0 / math.sqrt(3.0))
            volume = 0.0
            for xi in gauss:
                for eta in gauss:
                    for zeta in gauss:
                        jacobian = [[0.0] * 3 for _ in range(3)]
                        for point, (sx, sy, sz) in zip(points[:8], signs):
                            dxi = sx * (1 + sy * eta) * (1 + sz * zeta) / 8.0
                            deta = sy * (1 + sx * xi) * (1 + sz * zeta) / 8.0
                            dzeta = sz * (1 + sx * xi) * (1 + sy * eta) / 8.0
                            for coordinate in range(3):
                                jacobian[coordinate][0] += point[coordinate] * dxi
                                jacobian[coordinate][1] += point[coordinate] * deta
                                jacobian[coordinate][2] += point[coordinate] * dzeta
                        det = (
                            jacobian[0][0] * (jacobian[1][1] * jacobian[2][2] - jacobian[1][2] * jacobian[2][1]) -
                            jacobian[0][1] * (jacobian[1][0] * jacobian[2][2] - jacobian[1][2] * jacobian[2][0]) +
                            jacobian[0][2] * (jacobian[1][0] * jacobian[2][1] - jacobian[1][1] * jacobian[2][0]))
                        volume += abs(det)
            domain_measure += volume
        elif element.element_type in (7, 14, 19):
            base = points[:4]
            apex = points[4]
            for indices in ((0, 1, 2), (0, 2, 3)):
                a, b, c = (base[i] for i in indices)
                u = [b[i] - a[i] for i in range(3)]
                v = [c[i] - a[i] for i in range(3)]
                w = [apex[i] - a[i] for i in range(3)]
                det = (
                    u[0] * (v[1] * w[2] - v[2] * w[1]) -
                    u[1] * (v[0] * w[2] - v[2] * w[0]) +
                    u[2] * (v[0] * w[1] - v[1] * w[0]))
                domain_measure += abs(det) / 6.0
        elif element.element_type in (6, 13, 18):
            # Split a straight-sided prism into three non-overlapping tetrahedra.
            p = points[:6]
            tetrahedra = ((0, 1, 2, 3), (1, 2, 4, 3), (2, 4, 5, 3))
            for i0, i1, i2, i3 in tetrahedra:
                a, b, c, d = (p[i] for i in (i0, i1, i2, i3))
                u = [b[i] - a[i] for i in range(3)]
                v = [c[i] - a[i] for i in range(3)]
                w = [d[i] - a[i] for i in range(3)]
                det = (
                    u[0] * (v[1] * w[2] - v[2] * w[1]) -
                    u[1] * (v[0] * w[2] - v[2] * w[0]) +
                    u[2] * (v[0] * w[1] - v[1] * w[0]))
                domain_measure += abs(det) / 6.0
    if not (math.isfinite(domain_measure) and domain_measure > 0.0):
        raise GmshMeshError("domain cells must have a finite positive measure")
    groups = []
    for (dimension, tag), name in sorted(physical_names.items()):
        groups.append({"dimension": dimension, "tag": tag, "name": name,
                       "element_count": physical_element_counts[(dimension, tag)]})
    empty_groups = [group for group in groups if group["element_count"] == 0]
    if empty_groups:
        labels = ", ".join(
            f"({group['dimension']}, {group['name']!r})" for group in empty_groups)
        raise GmshMeshError(f"physical groups have no mesh elements: {labels}")
    available_groups = {(group["dimension"], group["name"]) for group in groups}
    missing_groups = [group for group in required_groups if group not in available_groups]
    if missing_groups:
        labels = ", ".join(f"({dim}, {name!r})" for dim, name in missing_groups)
        raise GmshMeshError(f"required physical groups are missing: {labels}")
    return {
        "schema_version": 1,
        "format": "gmsh-ascii",
        "gmsh_version": version_text,
        "dimension": domain_dimension,
        "node_count": len(nodes),
        "element_count": len(elements),
        "elements_with_multiple_physical_tags": sum(
            len(element.physical_tags) > 1 for element in elements),
        "domain_measure": domain_measure,
        "measure_units": f"coordinate_units^{domain_dimension}",
        "domain_groups": domain_groups,
        "physical_groups": groups,
        "element_types": [
            {"dimension": dim, "type": ELEMENTS[type_id][2], "count": count}
            for (dim, type_id), count in sorted(type_counts.items())
        ],
    }


def inspect_gmsh(path: str | Path,
                 expected_dimension: int | None = None,
                 required_groups: tuple[tuple[int, str], ...] = (),
                 max_file_bytes: int = DEFAULT_MAX_FILE_BYTES) -> dict:
    """Inspect a Gmsh ASCII mesh and normalize malformed-input errors."""
    try:
        return _inspect_gmsh(path, expected_dimension, required_groups,
                             max_file_bytes)
    except GmshMeshError:
        raise
    except (ValueError, IndexError, OverflowError) as exc:
        raise GmshMeshError(f"malformed Gmsh mesh: {exc}") from exc


def _cluster_coordinates(values: list[float], tolerance: float) -> list[float]:
    """Sort coordinates and merge roundoff-level duplicates."""
    groups: list[list[float]] = []
    for value in sorted(values):
        if groups and value - groups[-1][-1] <= tolerance:
            groups[-1].append(value)
        else:
            groups.append([value])
    return [sum(group) / len(group) for group in groups]


def _coordinate_index(value: float, levels: list[float], tolerance: float,
                      axis: str) -> int:
    """Find a coordinate's unique structured-grid level."""
    import bisect

    insertion = bisect.bisect_left(levels, value)
    candidates = [index for index in (insertion - 1, insertion)
                  if 0 <= index < len(levels)]
    if not candidates:
        raise GmshMeshError(f"{axis} coordinate is outside the structured grid")
    closest = min(candidates, key=lambda index: abs(levels[index] - value))
    if abs(levels[closest] - value) > tolerance:
        raise GmshMeshError(f"{axis} coordinate does not lie on a grid line")
    return closest


def inspect_structured_quad_grid(
        path: str | Path,
        max_file_bytes: int = DEFAULT_MAX_FILE_BYTES,
        *, allow_missing_cells: bool = False,
        include_boundary_cells: bool = False) -> dict:
    """Inspect an ASCII Gmsh structured 2D linear-quad grid and its groups.

    Domain cells must form a non-overlapping, axis-aligned uniform Cartesian
    grid. By default the grid must be complete. If ``allow_missing_cells`` is
    true, missing grid locations represent removed cells; line elements must
    then cover every exposed active-cell edge exactly once. Each quad needs
    exactly one named 2D physical group. The returned ``cells_yx`` rows start
    at minimum y and contain physical group names or ``None`` for missing
    cells.
    """
    try:
        version_text, version, physical_names, nodes, elements = _read_gmsh_mesh(
            path, max_file_bytes)
        if version not in (2.2, 4.0, 4.1):
            raise GmshMeshError(
                "structured quadrilateral grids require ASCII MSH 2.2, 4.0, or 4.1")

        domain_elements = [
            element for element in elements
            if ELEMENTS[element.element_type][0] == 2
        ]
        if not domain_elements:
            raise GmshMeshError("structured quadrilateral grid has no 2D domain cells")
        for element in domain_elements:
            if element.element_type != 3:
                raise GmshMeshError(
                    "structured quadrilateral grid requires linear quadrilateral4 cells")
            if len(element.physical_tags) != 1:
                raise GmshMeshError(
                    "each domain cell must have exactly one named physical group")

        boundary_elements = [
            element for element in elements
            if ELEMENTS[element.element_type][0] == 1
        ]
        if not boundary_elements:
            raise GmshMeshError("structured quadrilateral grid has no boundary line elements")
        for element in boundary_elements:
            if element.element_type != 1:
                raise GmshMeshError(
                    "structured quadrilateral grid requires linear line2 boundary elements")
            if not element.physical_tags:
                raise GmshMeshError(
                    "each boundary line must belong to a named physical group")

        used_node_tags = {
            tag for element in domain_elements for tag in element.node_tags
        }
        domain_nodes = {tag: nodes[tag] for tag in used_node_tags}
        coordinate_scale = max(
            1.0,
            *(abs(value) for point in domain_nodes.values() for value in point),
        )
        raw_x = [point[0] for point in domain_nodes.values()]
        raw_y = [point[1] for point in domain_nodes.values()]
        extent_scale = max(max(raw_x) - min(raw_x), max(raw_y) - min(raw_y))
        tolerance = max(1e-10 * extent_scale,
                        32.0 * 2.220446049250313e-16 * coordinate_scale)
        z_levels = _cluster_coordinates(
            [point[2] for point in domain_nodes.values()], tolerance)
        if len(z_levels) != 1:
            raise GmshMeshError(
                "structured quadrilateral grid must lie in an axis-aligned XY plane")

        x_levels = _cluster_coordinates(raw_x, tolerance)
        y_levels = _cluster_coordinates(raw_y, tolerance)
        if len(x_levels) < 2 or len(y_levels) < 2:
            raise GmshMeshError("structured quadrilateral grid needs positive x and y extents")
        x_spacing = [b - a for a, b in zip(x_levels, x_levels[1:])]
        y_spacing = [b - a for a, b in zip(y_levels, y_levels[1:])]
        if (min(x_spacing) <= tolerance or
                max(x_spacing) - min(x_spacing) > tolerance):
            raise GmshMeshError("structured quadrilateral grid requires uniform x spacing")
        if (min(y_spacing) <= tolerance or
                max(y_spacing) - min(y_spacing) > tolerance):
            raise GmshMeshError("structured quadrilateral grid requires uniform y spacing")
        nx, ny = len(x_levels) - 1, len(y_levels) - 1
        cells_yx: list[list[str | None]] = [[None] * nx for _ in range(ny)]

        for element in domain_elements:
            if len(set(element.node_tags)) != 4:
                raise GmshMeshError("quadrilateral cell must reference four unique nodes")
            indexed = []
            for tag in element.node_tags:
                x, y, z = nodes[tag]
                if abs(z - z_levels[0]) > tolerance:
                    raise GmshMeshError(
                        "structured quadrilateral grid must lie in an axis-aligned XY plane")
                indexed.append((
                    _coordinate_index(x, x_levels, tolerance, "x"),
                    _coordinate_index(y, y_levels, tolerance, "y"),
                ))
            x_indices = sorted({item[0] for item in indexed})
            y_indices = sorted({item[1] for item in indexed})
            if len(x_indices) != 2 or len(y_indices) != 2:
                raise GmshMeshError("quadrilateral cell is not an axis-aligned rectangle")
            x0, x1 = x_indices
            y0, y1 = y_indices
            expected_corners = {(x0, y0), (x1, y0), (x1, y1), (x0, y1)}
            if (set(indexed) != expected_corners or x1 != x0 + 1 or y1 != y0 + 1):
                raise GmshMeshError(
                    "quadrilateral cell is not an axis-aligned structured-grid cell")
            if cells_yx[y0][x0] is not None:
                raise GmshMeshError("structured quadrilateral grid contains duplicate cells")
            physical_name = physical_names[(2, element.physical_tags[0])]
            cells_yx[y0][x0] = physical_name

        if any(cell is None for row in cells_yx for cell in row) and not allow_missing_cells:
            raise GmshMeshError("structured quadrilateral grid contains missing cells")

        edge_incidence: Counter[tuple[str, int, int]] = Counter()
        active_cell_count = 0
        for y, row in enumerate(cells_yx):
            for x, group in enumerate(row):
                if group is None:
                    continue
                active_cell_count += 1
                edge_incidence.update((
                    ("vertical", x, y), ("vertical", x + 1, y),
                    ("horizontal", x, y), ("horizontal", x, y + 1),
                ))
        if any(count not in (1, 2) for count in edge_incidence.values()):
            raise GmshMeshError(
                "active quadrilateral cells contain a non-manifold grid edge")
        expected_boundary_edges = {
            edge for edge, count in edge_incidence.items() if count == 1
        }
        seen_boundary_edges: set[tuple[str, int, int]] = set()
        boundary_counts: Counter[int] = Counter()
        boundary_measures: Counter[int] = Counter()
        boundary_cells_by_tag: dict[int, set[tuple[int, int]]] = {}
        for element in boundary_elements:
            if len(set(element.node_tags)) != 2:
                raise GmshMeshError("boundary line must reference two unique nodes")
            first, second = (nodes[tag] for tag in element.node_tags)
            if (abs(first[2] - z_levels[0]) > tolerance or
                    abs(second[2] - z_levels[0]) > tolerance):
                raise GmshMeshError("boundary line is outside the domain XY plane")
            x0 = _coordinate_index(first[0], x_levels, tolerance, "boundary x")
            x1 = _coordinate_index(second[0], x_levels, tolerance, "boundary x")
            y0 = _coordinate_index(first[1], y_levels, tolerance, "boundary y")
            y1 = _coordinate_index(second[1], y_levels, tolerance, "boundary y")
            if x0 == x1 and abs(first[0] - second[0]) <= tolerance:
                if abs(y0 - y1) != 1:
                    raise GmshMeshError(
                        "boundary lines must be single structured-grid edges")
                edge = ("vertical", x0, min(y0, y1))
            elif y0 == y1 and abs(first[1] - second[1]) <= tolerance:
                if abs(x0 - x1) != 1:
                    raise GmshMeshError(
                        "boundary lines must be single structured-grid edges")
                edge = ("horizontal", min(x0, x1), y0)
            else:
                raise GmshMeshError(
                    "boundary lines must be axis-aligned single grid edges")
            if edge in seen_boundary_edges:
                raise GmshMeshError("structured quadrilateral grid has duplicate boundary lines")
            if edge not in expected_boundary_edges:
                raise GmshMeshError(
                    "boundary lines must match exposed active-cell edges")
            seen_boundary_edges.add(edge)
            if edge[0] == "vertical":
                _, x, y = edge
                adjacent = ((x - 1, y), (x, y))
            else:
                _, x, y = edge
                adjacent = ((x, y - 1), (x, y))
            active_adjacent = [
                (cell_x, cell_y) for cell_x, cell_y in adjacent
                if (0 <= cell_x < nx and 0 <= cell_y < ny and
                    cells_yx[cell_y][cell_x] is not None)
            ]
            if len(active_adjacent) != 1:
                raise GmshMeshError(
                    "exposed boundary edge must have exactly one active cell")
            for physical_tag in element.physical_tags:
                boundary_counts[physical_tag] += 1
                boundary_measures[physical_tag] += math.hypot(
                    second[0] - first[0], second[1] - first[1])
                boundary_cells_by_tag.setdefault(physical_tag, set()).update(
                    active_adjacent)
        if seen_boundary_edges != expected_boundary_edges:
            raise GmshMeshError(
                "boundary lines must cover every exposed active-cell edge exactly once")

        boundary_groups = []
        for tag, count in sorted(boundary_counts.items()):
            group = {
                "name": physical_names[(1, tag)],
                "tag": tag,
                "count": count,
                "measure": boundary_measures[tag],
            }
            if include_boundary_cells:
                group["active_cells_xy"] = [
                    list(cell) for cell in sorted(
                        boundary_cells_by_tag.get(tag, set()),
                        key=lambda item: (item[1], item[0]))
                ]
            boundary_groups.append(group)
        return {
            "gmsh_version": version_text,
            "nx": nx,
            "ny": ny,
            "bounding_grid_subdivisions": [nx, ny],
            "active_cell_count": active_cell_count,
            "active_domain_measure": active_cell_count *
                sum(x_spacing) / nx * sum(y_spacing) / ny,
            "origin_xy": [x_levels[0], y_levels[0]],
            "spacing_xy": [sum(x_spacing) / nx, sum(y_spacing) / ny],
            "extent_xy": [x_levels[-1] - x_levels[0],
                          y_levels[-1] - y_levels[0]],
            "cells_yx": cells_yx,
            "boundary_groups": boundary_groups,
        }
    except GmshMeshError:
        raise
    except (ValueError, IndexError, OverflowError, KeyError) as exc:
        raise GmshMeshError(f"malformed structured quadrilateral mesh: {exc}") from exc


def inspect_structured_active_quad_grid(
        path: str | Path,
        max_file_bytes: int = DEFAULT_MAX_FILE_BYTES) -> dict:
    """Inspect a structured active-cell Q1 quad mesh with removed cells.

    Missing Cartesian grid locations are permitted. Every exposed edge of the
    remaining active cells must be represented by exactly one named linear
    boundary line; this includes reentrant boundaries around a removed notch.
    """
    return inspect_structured_quad_grid(
        path, max_file_bytes, allow_missing_cells=True,
        include_boundary_cells=True)
