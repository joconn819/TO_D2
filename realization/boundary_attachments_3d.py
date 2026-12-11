"""Preserve explicitly tagged 3D boundary cells in voxel realizations."""

from dataclasses import dataclass
import math
from typing import Mapping, Sequence

from density_grid_3d import DensityGrid3D


Cell3D = tuple[int, int, int]
_AXIS_COUNTS = {"x": "nx", "y": "ny", "z": "nz"}
_FACE_AXIS_SIDE = {
    "x_min": ("x", 0), "x_max": ("x", -1),
    "y_min": ("y", 0), "y_max": ("y", -1),
    "z_min": ("z", 0), "z_max": ("z", -1),
}


@dataclass(frozen=True)
class BoundaryAttachment3D:
    """A tagged rectangular region on one axis-aligned mesh boundary.

    ``ranges`` maps the two in-face coordinate axes to inclusive normalized
    intervals in ``[0, 1]``. For example, an ``x_max`` load patch may use
    ``{"y": (0.4, 0.6), "z": (0.4, 0.6)}``. Selected cell coordinates use
    ``(x, y, z)`` index order.
    """

    name: str
    kind: str
    face: str
    ranges: Mapping[str, tuple[float, float]]


@dataclass(frozen=True)
class BoundaryAttachmentCells3D:
    """Expanded cell region for one named boundary attachment."""

    name: str
    kind: str
    face: str
    cells: tuple[Cell3D, ...]
    added_cells: int


@dataclass(frozen=True)
class BoundaryAttachmentResult3D:
    """A copied binary ``[z][y][x]`` mask plus per-tag selected cells."""

    mask: tuple[tuple[tuple[int, ...], ...], ...]
    attachments: tuple[BoundaryAttachmentCells3D, ...]
    added_cells: int

    @property
    def support_tags(self) -> tuple[str, ...]:
        return tuple(item.name for item in self.attachments
                     if item.kind == "support")

    @property
    def load_tags(self) -> tuple[str, ...]:
        return tuple(item.name for item in self.attachments
                     if item.kind == "load")

    @property
    def sink_tags(self) -> tuple[str, ...]:
        return tuple(item.name for item in self.attachments
                     if item.kind == "sink")


def _dimensions(grid: DensityGrid3D) -> dict[str, int]:
    if not isinstance(grid, DensityGrid3D):
        raise ValueError("grid must be a DensityGrid3D")
    dimensions = {axis: getattr(grid, attribute)
                  for axis, attribute in _AXIS_COUNTS.items()}
    if any(type(count) is not int or count <= 0
           for count in dimensions.values()):
        raise ValueError("density grid dimensions must be positive integers")
    return dimensions


def _validate_mask(mask, dimensions):
    nx, ny, nz = dimensions["x"], dimensions["y"], dimensions["z"]
    if (not isinstance(mask, Sequence) or len(mask) != nz or
            any(not isinstance(plane, Sequence) or len(plane) != ny
                for plane in mask) or
            any(not isinstance(row, Sequence) or len(row) != nx
                for plane in mask for row in plane)):
        raise ValueError("binary mask shape must be [nz][ny][nx]")
    normalized = []
    for plane in mask:
        normalized_plane = []
        for row in plane:
            normalized_row = []
            for value in row:
                if (type(value) not in (int, bool) or value not in (0, 1)):
                    raise ValueError("binary mask values must be zero or one")
                normalized_row.append(int(value))
            normalized_plane.append(normalized_row)
        normalized.append(normalized_plane)
    return normalized


def _validate_attachment(attachment, dimensions):
    if not isinstance(attachment, BoundaryAttachment3D):
        raise ValueError("attachments must be BoundaryAttachment3D values")
    if not isinstance(attachment.name, str) or not attachment.name.strip():
        raise ValueError("attachment tag name must be non-empty")
    if (not isinstance(attachment.kind, str) or
            attachment.kind not in {"support", "load", "sink"}):
        raise ValueError("attachment kind must be support, load, or sink")
    if (not isinstance(attachment.face, str) or
            attachment.face not in _FACE_AXIS_SIDE):
        raise ValueError("attachment face must be one of the six axis boundaries")
    fixed_axis, _ = _FACE_AXIS_SIDE[attachment.face]
    transverse_axes = set(dimensions) - {fixed_axis}
    if not isinstance(attachment.ranges, Mapping):
        raise ValueError("attachment ranges must map the in-face axes to intervals")
    if set(attachment.ranges) != transverse_axes:
        raise ValueError(
            "attachment ranges must contain exactly the two in-face axes "
            + ", ".join(sorted(transverse_axes))
        )
    for axis in transverse_axes:
        interval = attachment.ranges[axis]
        if (not isinstance(interval, (tuple, list)) or len(interval) != 2 or
                any(isinstance(value, bool) or
                    not isinstance(value, (int, float)) or
                    not math.isfinite(value) for value in interval)):
            raise ValueError(f"attachment range for {axis} must be two finite numbers")
        low, high = interval
        if not 0.0 <= low < high <= 1.0:
            raise ValueError(
                f"attachment range for {axis} must be ordered inside [0, 1]"
            )


def _selected_indices(count: int, interval, *, positive_area: bool) -> tuple[int, ...]:
    low, high = interval
    if positive_area:
        return tuple(
            index for index in range(count)
            if min(high, (index + 1) / count) > max(low, index / count)
        )

    centers = tuple((index + 0.5) / count for index in range(count))
    selected = tuple(index for index, center in enumerate(centers)
                     if low <= center <= high)
    if selected:
        return selected
    target = 0.5 * (low + high)
    # Preserve the existing sink behavior: select the containing cell, with
    # an exact center-on-boundary tie going to the upper-index cell.
    return (min(count - 1, int(target * count)),)


def add_voxel_boundary_attachments(
    grid: DensityGrid3D,
    mask: Sequence,
    attachments: Sequence[BoundaryAttachment3D],
) -> BoundaryAttachmentResult3D:
    """Union named boundary patches into a copy of a thresholded voxel mask.

    The input mask must be binary and ordered ``[z][y][x]``. Load and support
    patches retain every whole boundary voxel with
    positive-area intersection on both in-face axes; edge-only contact is
    excluded. Sink patches retain the previous cell-center selection and
    nearest-cell fallback. Overlap is rejected because it would make
    cell-to-tag provenance ambiguous.
    """
    dimensions = _dimensions(grid)
    normalized_mask = _validate_mask(mask, dimensions)
    normalized_attachments = tuple(attachments)
    if not normalized_attachments:
        raise ValueError("at least one boundary attachment is required")

    seen_names: set[str] = set()
    claimed_cells: set[Cell3D] = set()
    expanded = []
    added_total = 0
    for attachment in normalized_attachments:
        _validate_attachment(attachment, dimensions)
        name = attachment.name.strip()
        if name in seen_names:
            raise ValueError("attachment names must be unique")
        seen_names.add(name)

        fixed_axis, fixed_side = _FACE_AXIS_SIDE[attachment.face]
        axes = ("x", "y", "z")
        fixed_index = 0 if fixed_side == 0 else dimensions[fixed_axis] - 1
        in_face_axes = tuple(axis for axis in axes if axis != fixed_axis)
        first_axis, second_axis = in_face_axes
        first_indices = _selected_indices(
            dimensions[first_axis], attachment.ranges[first_axis],
            positive_area=attachment.kind != "sink"
        )
        second_indices = _selected_indices(
            dimensions[second_axis], attachment.ranges[second_axis],
            positive_area=attachment.kind != "sink"
        )
        cells = []
        added = 0
        for first_index in first_indices:
            for second_index in second_indices:
                indices = {fixed_axis: fixed_index,
                           first_axis: first_index,
                           second_axis: second_index}
                cell = (indices["x"], indices["y"], indices["z"])
                if cell in claimed_cells:
                    raise ValueError("attachment boundary cells overlap ambiguously")
                claimed_cells.add(cell)
                cells.append(cell)
                x, y, z = cell
                if normalized_mask[z][y][x] == 0:
                    normalized_mask[z][y][x] = 1
                    added += 1
        if not cells:
            raise ValueError("attachment did not select any boundary cells")
        added_total += added
        expanded.append(BoundaryAttachmentCells3D(
            name=name,
            kind=attachment.kind,
            face=attachment.face,
            cells=tuple(cells),
            added_cells=added,
        ))

    immutable_mask = tuple(tuple(tuple(row) for row in plane)
                           for plane in normalized_mask)
    return BoundaryAttachmentResult3D(
        mask=immutable_mask,
        attachments=tuple(expanded),
        added_cells=added_total,
    )
