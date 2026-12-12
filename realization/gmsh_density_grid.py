"""Map imported active-cell densities to a sparse structured 2D grid."""

from dataclasses import dataclass
import math
from typing import Mapping, Sequence

from boundary_attachments import BoundaryAttachmentResult
from density_input import DensityGrid2D
from realization_profile import extract_profile


@dataclass(frozen=True)
class GmshBoundaryAttachment:
    """Cells adjoining a named Gmsh boundary physical group.

    ``cells`` use ``(x, y)`` coordinates in the bounding structured grid.
    Unlike :class:`BoundaryAttachment`, the group may be an internal/reentrant
    edge of the bounding rectangle, such as the L-bracket's inner load edge.
    """

    name: str
    kind: str
    physical_group: str
    cells: tuple[tuple[int, int], ...]

    @property
    def side(self) -> str:
        """Return the named group for consumers of boundary attachments."""
        return self.physical_group


@dataclass(frozen=True)
class GmshDensityGrid:
    """A sparse regular grid and explicit active-index attachment map."""

    grid: DensityGrid2D
    active_cell_coordinates: tuple[tuple[int, int], ...]
    attachments: tuple[GmshBoundaryAttachment, ...]


def gmsh_density_grid(
    mesh: Mapping,
    active_cell_centers: Sequence[Sequence[float]],
    active_cell_densities: Sequence[float],
    *,
    clamp_group: str,
    load_group: str,
) -> GmshDensityGrid:
    """Map arrays ordered by deal.II ``active_cell_index`` to a grid.

    Cell centers are the explicit bridge between the deal.II order and the
    Cartesian coordinates used by the realization pipeline. The function
    does not assume deal.II order matches Gmsh element order or row-major grid
    order. Cells absent from the imported mesh (the L-bracket notch) remain
    zero in the returned density grid.
    """
    try:
        nx, ny = mesh["effective_subdivisions"][:2]
        origin_x, origin_y = mesh["origin"][:2]
        spacing_x, spacing_y = mesh["cell_spacing"][:2]
        active_count = mesh["active_cell_count"]
        expected_cells_raw = mesh["active_cells_xy"]
        groups = mesh["gmsh_boundary_groups"]
    except (KeyError, TypeError, ValueError) as error:
        raise ValueError("resolved Gmsh mesh metadata is incomplete") from error

    if (type(nx) is not int or type(ny) is not int or nx <= 0 or ny <= 0 or
            type(active_count) is not int or active_count <= 0):
        raise ValueError("Gmsh mesh dimensions and active-cell count must be positive")
    if (not isinstance(expected_cells_raw, Sequence) or
            isinstance(expected_cells_raw, (str, bytes))):
        raise ValueError("Gmsh mesh active_cells_xy metadata is invalid")
    expected_cells = set()
    for raw_cell in expected_cells_raw:
        if (not isinstance(raw_cell, Sequence) or len(raw_cell) != 2 or
                any(type(value) is not int for value in raw_cell)):
            raise ValueError("Gmsh mesh active_cells_xy metadata is invalid")
        x, y = raw_cell
        if not 0 <= x < nx or not 0 <= y < ny:
            raise ValueError("Gmsh mesh active_cells_xy contains an out-of-range cell")
        expected_cells.add((x, y))
    if len(expected_cells) != active_count or len(expected_cells_raw) != active_count:
        raise ValueError("Gmsh mesh active_cells_xy does not match active_cell_count")
    geometry = (origin_x, origin_y, spacing_x, spacing_y)
    if (not all(math.isfinite(value) for value in geometry) or
            spacing_x <= 0.0 or spacing_y <= 0.0):
        raise ValueError("Gmsh mesh coordinates and spacing must be finite and positive")
    if (len(active_cell_centers) != active_count or
            len(active_cell_densities) != active_count):
        raise ValueError(
            "active-cell centers and densities must match mesh.active_cell_count"
        )

    coordinates: list[tuple[int, int]] = []
    active_set: set[tuple[int, int]] = set()
    density_rows = [[0.0 for _ in range(nx)] for _ in range(ny)]
    tolerance = max(spacing_x, spacing_y, 1.0) * 1e-9
    for active_index, (center, density) in enumerate(zip(
            active_cell_centers, active_cell_densities)):
        if len(center) != 2 or not all(math.isfinite(float(v)) for v in center):
            raise ValueError(
                f"active-cell center {active_index} must contain finite x,y values"
            )
        x_position = (float(center[0]) - origin_x) / spacing_x - 0.5
        y_position = (float(center[1]) - origin_y) / spacing_y - 0.5
        x, y = round(x_position), round(y_position)
        if (not 0 <= x < nx or not 0 <= y < ny or
                abs(x_position - x) * spacing_x > tolerance or
                abs(y_position - y) * spacing_y > tolerance):
            raise ValueError(
                f"active-cell center {active_index} does not match a grid cell center"
            )
        coordinate = (x, y)
        if coordinate in active_set:
            raise ValueError(f"multiple active cells map to grid coordinate {coordinate}")
        if not math.isfinite(float(density)) or not 0.0 <= density <= 1.0:
            raise ValueError(f"active-cell density {active_index} must be in [0, 1]")
        active_set.add(coordinate)
        coordinates.append(coordinate)
        density_rows[y][x] = float(density)

    if len(active_set) != active_count:
        raise ValueError("active-cell centers do not uniquely cover the active mesh")
    if active_set != expected_cells:
        raise ValueError(
            "active-cell centers do not map to the resolved Gmsh active-cell mask"
        )

    boundary_groups = {group.get("name"): group for group in groups}
    attachments = []
    for group_name, kind in ((clamp_group, "support"), (load_group, "load")):
        group = boundary_groups.get(group_name)
        if not isinstance(group, Mapping):
            raise ValueError(f"named Gmsh boundary group not found: {group_name}")
        cells = group.get("active_cells_xy")
        if not isinstance(cells, Sequence) or not cells:
            raise ValueError(
                f"Gmsh boundary group {group_name} has no adjacent active cells"
            )
        normalized = []
        for raw_cell in cells:
            if (not isinstance(raw_cell, Sequence) or len(raw_cell) != 2 or
                    any(type(value) is not int for value in raw_cell)):
                raise ValueError(
                    f"Gmsh boundary group {group_name} has an invalid adjacent cell"
                )
            cell = (raw_cell[0], raw_cell[1])
            if cell not in active_set:
                raise ValueError(
                    f"Gmsh boundary group {group_name} refers to a non-active cell {cell}"
                )
            normalized.append(cell)
        if len(set(normalized)) != len(normalized):
            raise ValueError(
                f"Gmsh boundary group {group_name} repeats an adjacent active cell"
            )
        attachments.append(GmshBoundaryAttachment(
            name=group_name,
            kind=kind,
            physical_group=group_name,
            cells=tuple(normalized),
        ))

    grid = DensityGrid2D(
        nx=nx,
        ny=ny,
        origin=(float(origin_x), float(origin_y)),
        spacing=(float(spacing_x), float(spacing_y)),
        dimensions=(nx * float(spacing_x), ny * float(spacing_y)),
        density=tuple(tuple(row) for row in density_rows),
    )
    return GmshDensityGrid(grid, tuple(coordinates), tuple(attachments))


def add_gmsh_boundary_attachments(
    density_field: GmshDensityGrid,
    threshold: float,
) -> BoundaryAttachmentResult:
    """Threshold an imported sparse density grid and retain named group cells.

    Attachments are accepted only when they adjoin active imported cells. The
    bounding-grid notch is never filled because no attachment may target a
    coordinate absent from ``active_cell_coordinates``.
    """
    if not isinstance(density_field, GmshDensityGrid):
        raise ValueError("density_field must be a GmshDensityGrid")
    if not math.isfinite(threshold) or not 0.0 <= threshold <= 1.0:
        raise ValueError("realization threshold must be finite and in [0, 1]")

    initial = extract_profile(
        density_field.grid, threshold, require_single_component=False
    )
    mask = [list(row) for row in initial.mask]
    active_cells = set(density_field.active_cell_coordinates)
    claimed_cells: set[tuple[int, int]] = set()
    added_cells = 0
    for attachment in density_field.attachments:
        if attachment.kind not in {"support", "load"}:
            raise ValueError("Gmsh L-bracket attachments must be supports or loads")
        for x, y in attachment.cells:
            cell = (x, y)
            if cell not in active_cells:
                raise ValueError(
                    f"attachment {attachment.name} targets an absent mesh cell {cell}"
                )
            if cell in claimed_cells:
                raise ValueError(
                    f"Gmsh support/load attachments overlap at cell {cell}"
                )
            claimed_cells.add(cell)
            if not mask[y][x]:
                mask[y][x] = 1
                added_cells += 1

    attached_grid = DensityGrid2D(
        nx=density_field.grid.nx,
        ny=density_field.grid.ny,
        origin=density_field.grid.origin,
        spacing=density_field.grid.spacing,
        dimensions=density_field.grid.dimensions,
        density=tuple(tuple(float(value) for value in row) for row in mask),
    )
    profile = extract_profile(attached_grid, threshold=0.5)
    cell_area = profile.spacing[0] * profile.spacing[1]
    # Return the existing result shape so the extrusion and realization
    # record pipeline can consume it. ``attachments`` retain group provenance.
    return BoundaryAttachmentResult(
        profile=profile,
        attachments=density_field.attachments,
        added_cells=added_cells,
        added_area=added_cells * cell_area,
    )
