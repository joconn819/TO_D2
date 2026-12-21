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

## Independent operation checks

The CLI now accepts `--protected-faces` with a JSON array of entries
such as `[0,1,2,"x_min"]`. Each specified cell must be present and its
neighbor on that side must be empty or outside the box. Each operation
preserves both conditions. Every intermediate mask is surface-checked
before the next operation. Reports include physical bounds before and
after, area and volume changes, and boundary triangle counts. A regression
case rejects a diagonal contact after smoothing even though later removal
of two isolated cells would hide it.

The reference is a unit cube of 4×4×4 voxels, with a fixed x-min face
and an exposed 0.25×0.25 load patch at x=1. Each test starts separately.
The distance column is the maximum of both directed nearest-center
distances between occupied sets in physical coordinates.

| Operation | Input volume | Input surface area | Maximum center distance |
|---|---:|---:|---:|
| Remove protrusion by one smoothing step | 1.015625 | 6.250 | 0.25 |
| Remove a detached singleton | 1.015625 | 6.375 | 0.75 |
| Fill a one-voxel enclosed cavity | 0.984375 | 6.375 | 0.25 |
| Screen at radius 0.25 | 1 | 6 | 0 |

The feature screen flags 32 cells but makes no edits. The four resulting
STLs are byte-identical. Each has volume 1 and area 6, passes closed
oriented surface and vertex checks, and passes OCP self-interference and
named-face checks before and after STEP export. The common solid gives
compliance 0.028620 on 883 tetrahedra with relative free residual 7.95e-11
or less and force and moment errors below 7e-13. These measurements
qualify the fixture. The generic voxel tool does not run a CAD kernel.

[Report, common STL, STEP and resources](../docs/assets/data/voxel-control-audit-20261221/)
can be regenerated with NumPy, SciPy, TetGen and OCP.

```sh
ulimit -v 4194304
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
timeout 180 python3 benchmarks/voxel_control_audit.py /tmp/voxel-audit
python3 tests/test_voxel_controls.py
```
