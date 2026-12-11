# Fixed-density heat solve on imported Gmsh meshes

## Scope

The heat solver can now run a fixed-density Q1 reference on an imported 2D Gmsh mesh. The current reference contract is deliberately narrow: ASCII MSH 2.x or 4.x, linear quadrilaterals, a single named physical domain, constant conductivity, uniform source, one named boundary group assigned a constant Dirichlet temperature, and insulated conditions on the remaining named boundaries. The Python `gmsh-heat-reference` command validates this contract before invoking the compiled deal.II path. Boundary physical IDs are explicitly remapped to the solver's boundary IDs.

Two unit-square fixtures exercise MSH 2.2 and MSH 4.1. For each, the imported solve was compared in the C++ test to the equivalent generated one-cell Q1 square with source 1, unit conductivity, zero temperature on the left, and insulation elsewhere. Both imported meshes reproduce the generated four-DoF response and temperature vector to 1e-12. The command-line reference returns compliance 0.25, source integral 1, and relative linear-solve residual 1.76e-16.

Focused verification passed: `heat_manufactured` (including both imported formats), seven `tests.test_gmsh_mesh` tests, and Python byte-compilation of the CLI tools.

## Limits and next steps

This is fixed-density response verification, not an academic benchmark or an imported-mesh optimization path. It does not yet support triangles, higher-order or curved elements, multiple physical tags per cell, multiple material regions, nonconstant conductivity, general flux/Robin conditions, 3D FE import, or imported-mesh optimization. The inspector's broader element support does not imply solver support. Next add independent imported elasticity support/load parity, then broaden heat boundary/source contracts and move toward compact active-cell indexing before optimization support.
