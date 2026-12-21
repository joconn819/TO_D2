# Voxel geometry controls

The standalone 3D control tool offers six-neighbor majority smoothing,
face-connected small-component removal, and filling of small enclosed void
components. Each requested operation records volume, surface area, component
count and changed volume. Protected occupied cells can be supplied as a JSON
list of zero-based `[x,y,z]` indices and are restored after each operation.
Protect attachment cells explicitly when needed.

The optional minimum-feature screen reports cells removed by a discrete
spherical opening. It is a grid-resolution-dependent indicator and can flag
corners as well as thin members. It does not modify the solid or certify a
continuous minimum width. The radius must span at least one cell on every
axis. The tool validates the resulting voxel surface for closure, orientation
and manifold vertices. It supports up to 250,000 input cells.

## Example

```sh
python3 tools/control_voxel_geometry.py \
  docs/assets/data/heat-volume-to-sink-3d-realization/density.vtu \
  build/controlled.stl build/controls.json \
  --smoothing-steps 1 --remove-components-below 2 \
  --fill-holes-at-most 2 --feature-radius 0.084
python3 tests/test_voxel_controls.py
```

The 12³ heat example retains 576 voxels after the requested operations.
Its volume is 0.333333 and its surface area is 3.333333. The feature screen
flags 96 cells. Synthetic tests exercise removal of a protrusion, filling an
enclosed hole, component removal, protected cells and rejection of invalid
protection. [Raw output](../docs/assets/data/voxel-controls-20261220/) records
the operation measures.

The controls produce a grid-aligned surface. Any changed design requires
independent solid reanalysis and attachment verification before use.
