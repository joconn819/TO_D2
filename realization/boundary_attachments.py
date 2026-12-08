"""Explicit one-cell strips that preserve boundary conditions in realizations."""

from dataclasses import dataclass
import math
from typing import Sequence

from density_input import DensityGrid2D
from realization_profile import PlanarProfile, extract_profile


@dataclass(frozen=True)
class BoundaryAttachment:
    """A tagged set of boundary cells that must remain in the realized part.

    Each cell is ``(x, y)`` in the profile's row-major cell-index convention.
    ``side`` is one of ``left``, ``right``, ``bottom``, or ``top``.
    """

    name: str
    kind: str
    side: str
    cells: tuple[tuple[int, int], ...]


@dataclass(frozen=True)
class BoundaryAttachmentResult:
    profile: PlanarProfile
    attachments: tuple[BoundaryAttachment, ...]
    added_cells: int
    added_area: float

    @property
    def support_tags(self) -> tuple[str, ...]:
        return tuple(item.name for item in self.attachments if item.kind == "support")

    @property
    def load_tags(self) -> tuple[str, ...]:
        return tuple(item.name for item in self.attachments if item.kind == "load")

    @property
    def sink_tags(self) -> tuple[str, ...]:
        return tuple(item.name for item in self.attachments if item.kind == "sink")


def _validate_attachment(
    attachment: BoundaryAttachment, nx: int, ny: int
) -> None:
    if not isinstance(attachment, BoundaryAttachment):
        raise ValueError("attachments must be BoundaryAttachment values")
    if not isinstance(attachment.name, str) or not attachment.name.strip():
        raise ValueError("attachment tag name must be non-empty")
    if attachment.kind not in {"support", "load", "sink"}:
        raise ValueError("attachment kind must be support, load, or sink")
    if attachment.side not in {"left", "right", "bottom", "top"}:
        raise ValueError("attachment side must be left, right, bottom, or top")
    if not attachment.cells:
        raise ValueError("attachment must name at least one boundary cell")
    if len(set(attachment.cells)) != len(attachment.cells):
        raise ValueError("attachment contains duplicate cells")
    for cell in attachment.cells:
        if (not isinstance(cell, tuple) or len(cell) != 2 or
                any(type(index) is not int for index in cell)):
            raise ValueError("attachment cells must be integer (x, y) pairs")
        x, y = cell
        if not 0 <= x < nx or not 0 <= y < ny:
            raise ValueError("attachment cell is outside the density grid boundary")
        on_side = {
            "left": x == 0,
            "right": x == nx - 1,
            "bottom": y == 0,
            "top": y == ny - 1,
        }[attachment.side]
        if not on_side:
            raise ValueError(
                f"attachment cell {(x, y)} does not lie on the {attachment.side} boundary"
            )


def add_boundary_attachments(
    profile: PlanarProfile,
    attachments: Sequence[BoundaryAttachment],
) -> BoundaryAttachmentResult:
    """Retain explicit boundary strips and rebuild the connected profile.

    The requested cells are unioned with the thresholded density mask. Cells
    already present do not add area. The combined profile must remain a single
    edge-connected component and have unambiguous boundary loops.
    """
    if not isinstance(profile, PlanarProfile):
        raise ValueError("profile must be a PlanarProfile")
    if not attachments:
        raise ValueError("at least one support or load attachment is required")
    if not math.isfinite(profile.spacing[0] * profile.spacing[1]):
        raise ValueError("profile cell area must be finite")

    normalized = tuple(attachments)
    seen_tags: set[tuple[str, str]] = set()
    claimed_cells: set[tuple[int, int]] = set()
    mask = [list(row) for row in profile.mask]
    added_cells = 0
    for attachment in normalized:
        _validate_attachment(attachment, profile.nx, profile.ny)
        tag_key = (attachment.kind, attachment.name.strip())
        if tag_key in seen_tags:
            raise ValueError("attachment tags must be unique within each boundary kind")
        seen_tags.add(tag_key)
        for x, y in attachment.cells:
            if (x, y) in claimed_cells:
                raise ValueError("attachment boundary cells overlap ambiguously")
            claimed_cells.add((x, y))
            if not mask[y][x]:
                mask[y][x] = 1
                added_cells += 1

    density_grid = DensityGrid2D(
        nx=profile.nx,
        ny=profile.ny,
        origin=profile.origin,
        spacing=profile.spacing,
        dimensions=profile.dimensions,
        density=tuple(tuple(float(value) for value in row) for row in mask),
    )
    updated_profile = extract_profile(density_grid, threshold=0.5)
    cell_area = profile.spacing[0] * profile.spacing[1]
    return BoundaryAttachmentResult(
        profile=updated_profile,
        attachments=normalized,
        added_cells=added_cells,
        added_area=added_cells * cell_area,
    )
