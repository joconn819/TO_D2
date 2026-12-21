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
Other imported mesh types and general piecewise grids remain open.

The [independent reference](elasticity_sampled_body_force.py) uses SciPy
interpolation and Q1 quadrature on a shifted mesh. It checks the integrated
vertical force, compliance derivative, first OC update and final compliance.
Both backends pass. The [3D reference](elasticity_sampled_body_force_3d.py) also checks all force components and moment balance against independent Q1 assembly. See the [3D results](../docs/assets/data/elasticity-sampled-body-force-3d-20261221.json). The maximum density difference is 2.45e−8 and the
initial compliance difference is below 1.69e−14 relative.
See the [results](../docs/assets/data/elasticity-sampled-body-force-20261221.json).

Run with `build/reference-venv/bin/python benchmarks/elasticity_sampled_body_force.py --serial build/repo-serial/projection-bin/topd2 --cuda build/repo-cuda/projection-bin/topd2`.

Run the 3D check with `build/reference-venv/bin/python benchmarks/elasticity_sampled_body_force_3d.py --serial build/repo-serial/projection-bin/topd2 --cuda build/repo-cuda/projection-bin/topd2`.

The imported true-notch L-bracket also accepts a global 2×2 bilinear
Cartesian grid with assembled MMA. It is integrated over the active Gmsh
cells and added to the named-boundary vertical resultant. The reported
requested and applied vertical resultant fields describe the boundary
traction alone. The imported path excludes stress constraints and solid
realization. Its [independent check](l_bracket_sampled_body_force.py)
matches initial and final compliance within 1.68e−12 relative and the
analytical body-force resultant within 5.56e−17 on both backends.
See the [results](../docs/assets/data/l-bracket-sampled-body-force-20261221.json).
