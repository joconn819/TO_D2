"""Join a cell-density grid to an oriented physical 2D profile."""

from dataclasses import dataclass
import math
from pathlib import Path

from density_input import DensityGrid2D, read_vtu_density, threshold_mask
from planar_profile import trace_boundary_loops


Point2D = tuple[float, float]


@dataclass(frozen=True)
class PhysicalBoundaryLoop:
    """A closed boundary loop expressed in the VTU's physical coordinates."""

    points: tuple[Point2D, ...]
    signed_area: float

    @property
    def is_hole(self) -> bool:
        return self.signed_area < 0.0


@dataclass(frozen=True)
class PlanarProfile:
    """A thresholded density field and its physical-grid boundary loops."""

    nx: int
    ny: int
    origin: Point2D
    spacing: Point2D
    dimensions: Point2D
    threshold: float
    mask: tuple[tuple[int, ...], ...]
    loops: tuple[PhysicalBoundaryLoop, ...]
    retained_cells: int
    area: float


def extract_profile(
    grid: DensityGrid2D,
    threshold: float = 0.5,
    *,
    require_single_component: bool = True,
) -> PlanarProfile:
    """Threshold a density grid and map its loops into physical coordinates.

    Cells with density greater than or equal to ``threshold`` are retained.
    Outer boundaries are counterclockwise and hole boundaries are clockwise.
    Integer loop coordinates are scaled by the grid spacing and shifted by its
    origin. The reported area is the signed loop area, including holes.
    """
    if not isinstance(grid, DensityGrid2D):
        raise ValueError("grid must be a DensityGrid2D")
    if (grid.nx <= 0 or grid.ny <= 0 or len(grid.density) != grid.ny or
            any(len(row) != grid.nx for row in grid.density)):
        raise ValueError("density grid shape does not match its dimensions")
    if (not all(math.isfinite(value) for value in (*grid.origin, *grid.spacing,
                                                   *grid.dimensions)) or
            any(value <= 0.0 for value in grid.spacing) or
            any(value <= 0.0 for value in grid.dimensions)):
        raise ValueError("density grid coordinates and dimensions must be finite and positive")
    expected_dimensions = (grid.nx * grid.spacing[0],
                           grid.ny * grid.spacing[1])
    if any(not math.isclose(actual, expected, rel_tol=1e-10, abs_tol=1e-12)
           for actual, expected in zip(grid.dimensions, expected_dimensions)):
        raise ValueError("density grid dimensions do not match spacing and cell counts")

    mask = threshold_mask(grid, threshold)
    grid_loops = trace_boundary_loops(
        mask, require_single_component=require_single_component
    )
    physical_loops = []
    for loop in grid_loops:
        points = tuple((grid.origin[0] + x * grid.spacing[0],
                        grid.origin[1] + y * grid.spacing[1])
                       for x, y in loop.points)
        scale_area = grid.spacing[0] * grid.spacing[1]
        physical_loops.append(
            PhysicalBoundaryLoop(points, loop.signed_area * scale_area)
        )

    retained_cells = sum(sum(row) for row in mask)
    area = sum(loop.signed_area for loop in physical_loops)
    expected_area = retained_cells * grid.spacing[0] * grid.spacing[1]
    if not math.isclose(area, expected_area, rel_tol=1e-10, abs_tol=1e-12):
        raise ValueError("boundary-loop area does not match retained cell area")
    return PlanarProfile(
        nx=grid.nx,
        ny=grid.ny,
        origin=grid.origin,
        spacing=grid.spacing,
        dimensions=grid.dimensions,
        threshold=float(threshold),
        mask=tuple(tuple(row) for row in mask),
        loops=tuple(physical_loops),
        retained_cells=retained_cells,
        area=area,
    )


def profile_from_vtu(
    path: str | Path,
    threshold: float = 0.5,
    *,
    require_single_component: bool = True,
) -> PlanarProfile:
    """Read TO_D2 VTU density output and build a physical planar profile."""
    return extract_profile(
        read_vtu_density(path), threshold,
        require_single_component=require_single_component,
    )
