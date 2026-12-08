"""Boundary tracing for thresholded cell fields on a regular 2D grid."""

from collections import defaultdict, deque
from dataclasses import dataclass
from typing import Sequence


Point = tuple[int, int]


@dataclass(frozen=True)
class BoundaryLoop:
    """A closed grid-coordinate loop with material on its left side."""

    points: tuple[Point, ...]
    signed_area: float

    @property
    def is_hole(self) -> bool:
        """Whether this loop bounds a void enclosed by occupied cells."""
        return self.signed_area < 0.0


def _validate_mask(mask: Sequence[Sequence[int]]) -> tuple[list[list[bool]], int, int]:
    if not mask:
        raise ValueError("occupancy mask must be rectangular and non-empty")
    nx = len(mask[0])
    if nx == 0 or any(len(row) != nx for row in mask):
        raise ValueError("occupancy mask must be rectangular and non-empty")
    normalized = []
    for row in mask:
        if any(value not in (0, 1, False, True) for value in row):
            raise ValueError("occupancy mask values must be binary")
        normalized.append([bool(value) for value in row])
    if not any(value for row in normalized for value in row):
        raise ValueError("occupancy mask must contain at least one occupied cell")
    return normalized, nx, len(normalized)


def _component_count(occupied: list[list[bool]], nx: int, ny: int) -> int:
    seen: set[Point] = set()
    components = 0
    for y in range(ny):
        for x in range(nx):
            if not occupied[y][x] or (x, y) in seen:
                continue
            components += 1
            queue = deque([(x, y)])
            seen.add((x, y))
            while queue:
                cx, cy = queue.popleft()
                for neighbor in ((cx - 1, cy), (cx + 1, cy),
                                 (cx, cy - 1), (cx, cy + 1)):
                    px, py = neighbor
                    if (0 <= px < nx and 0 <= py < ny and occupied[py][px]
                            and neighbor not in seen):
                        seen.add(neighbor)
                        queue.append(neighbor)
    return components


def _signed_area(points: tuple[Point, ...]) -> float:
    return 0.5 * sum(
        x0 * y1 - x1 * y0
        for (x0, y0), (x1, y1) in zip(points, points[1:])
    )


def trace_boundary_loops(
    mask: Sequence[Sequence[int]], *, require_single_component: bool = True
) -> list[BoundaryLoop]:
    """Trace oriented boundaries of occupied regular-grid cells.

    ``mask`` is row-major, with ``mask[y][x]`` selecting the cell at grid
    index ``(x, y)``. Edges use integer grid coordinates, so physical cell
    spacing and origin can be applied by a later geometry stage. Outer loops
    have positive signed area (counterclockwise) and hole loops have negative
    signed area. Edge-disconnected regions are rejected by default. Any
    vertex with ambiguous branching, including diagonal point contacts, is
    rejected because its boundary cannot be represented as unambiguous simple
    loops.
    """
    occupied, nx, ny = _validate_mask(mask)
    components = _component_count(occupied, nx, ny)
    if require_single_component and components != 1:
        raise ValueError(
            f"occupancy must be one edge-connected component; found {components}"
        )

    edges: list[tuple[Point, Point]] = []
    for y in range(ny):
        for x in range(nx):
            if not occupied[y][x]:
                continue
            if y == 0 or not occupied[y - 1][x]:
                edges.append(((x, y), (x + 1, y)))
            if x + 1 == nx or not occupied[y][x + 1]:
                edges.append(((x + 1, y), (x + 1, y + 1)))
            if y + 1 == ny or not occupied[y + 1][x]:
                edges.append(((x + 1, y + 1), (x, y + 1)))
            if x == 0 or not occupied[y][x - 1]:
                edges.append(((x, y + 1), (x, y)))

    outgoing: dict[Point, list[Point]] = defaultdict(list)
    incoming_count: dict[Point, int] = defaultdict(int)
    for start, end in edges:
        outgoing[start].append(end)
        incoming_count[end] += 1
    vertices = set(outgoing) | set(incoming_count)
    if any(len(outgoing[vertex]) != 1 or incoming_count[vertex] != 1
           for vertex in vertices):
        raise ValueError(
            "boundary has a point contact or non-manifold vertex; "
            "separate regions before tracing"
        )

    unvisited = set(edges)
    loops = []
    while unvisited:
        start_edge = min(unvisited)
        start, next_point = start_edge
        points = [start, next_point]
        unvisited.remove(start_edge)
        current = next_point
        while current != start:
            next_vertex = outgoing[current][0]
            edge = (current, next_vertex)
            if edge not in unvisited:
                raise ValueError("boundary traversal encountered a repeated edge")
            unvisited.remove(edge)
            points.append(next_vertex)
            current = next_vertex
        loop_points = tuple(points)
        area = _signed_area(loop_points)
        if area == 0.0:
            raise ValueError("boundary loop has zero signed area")
        loops.append(BoundaryLoop(loop_points, area))

    loops.sort(key=lambda loop: (-abs(loop.signed_area), loop.points[0]))
    return loops
