# Sampled Cartesian body force

Generated 2D and 3D cantilever cases accept `load.sampled_body_force` as a
case-relative JSON file. The [example grid](../cases/loads/cantilever-body-force-2d.json)
stores force per unit volume in global Cartesian x/y components. The unit
label documents the caller's consistent unit system. Plane strain uses unit
out-of-plane thickness. The force is added to the specified end traction.
Set the traction to zero for a body-force-only case.

The grid covers the physical mesh bounds. The 3D example uses trilinear interpolation and x/y/z components. Its nodes are uniformly spaced,
with x varying fastest in the flattened `values` array. The interpolation
is bilinear. Grid lines must coincide with mesh cell faces, and the grid is
limited to 4,096 nodes and 256 KiB. These restrictions allow cell quadrature
to integrate the interpolated force against Q1 or Q2 basis functions.
The runner archives the input beside the resolved case.

The current contract covers generated 2D/3D assembled NAND elasticity with
OC or MMA and a compliance objective. Regions, additional load cases,
response constraints, checkpoints and solid realization are rejected.
The imported bracket contract is described below.

The [independent reference](elasticity_sampled_body_force.py) uses SciPy
interpolation and Q1 quadrature on a shifted mesh. It checks the integrated
vertical force, compliance derivative, first OC update and final compliance.
Both backends pass. The [3D reference](elasticity_sampled_body_force_3d.py) also checks all force components and moment balance against independent Q1 assembly. See the [3D results](../docs/assets/data/elasticity-sampled-body-force-3d-20261221.json). The maximum density difference is 2.45e−8 and the
initial compliance difference is below 1.69e−14 relative.
See the [results](../docs/assets/data/elasticity-sampled-body-force-20261221.json).

Run with `build/reference-venv/bin/python benchmarks/elasticity_sampled_body_force.py --serial build/repo-serial/projection-bin/topd2 --cuda build/repo-cuda/projection-bin/topd2`.

Run the 3D check with `build/reference-venv/bin/python benchmarks/elasticity_sampled_body_force_3d.py --serial build/repo-serial/projection-bin/topd2 --cuda build/repo-cuda/projection-bin/topd2`.

## Imported L-bracket

The [piecewise example](../cases/l-bracket-piecewise-body-force-2d.json)
combines 15 Cartesian force vectors on a 5 × 3 grid with a −1 named-edge
traction resultant. The 20 × 20 bounding grid has 256 physical cells.
Its missing corner contributes no force. The checked grid has a total
body force of (0.0490415, −0.251145) at unit thickness. The application
reports the requested and applied **boundary** resultant separately from
the body field. Each grid interval spans an integer number of mesh cells.
The native operator checks the cell vertices against the interpolation
patches and the case inspector checks the measured mesh subdivisions.

The [independent check](l_bracket_sampled_body_force.py) assembles Q1
loads with SciPy interpolation and integrates each patch clipped to the
two arms using its midpoint. The two body resultants agree within
5.56 × 10⁻¹⁷. For both 2 × 2 and 5 × 3 inputs, initial and one-update
final compliance match independent solves within 1.64 × 10⁻¹² relative
on both builds. The comparison uses exported physical densities for
the second solve. It also checks the archived force file and volume.
[Results](../docs/assets/data/l-bracket-sampled-body-force-20261222.json).

Use assembled MMA, the regular Q1 bracket mesh and compliance. The current
body-force path excludes stress constraints, domain roles and sharp replay.

```sh
build/reference-venv/bin/python benchmarks/l_bracket_sampled_body_force.py \
  --serial build/repo-serial/projection-bin/topd2 \
  --cuda build/repo-cuda/projection-bin/topd2
```
