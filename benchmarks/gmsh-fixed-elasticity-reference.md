# Fixed-density elasticity solve on imported Gmsh meshes

## Scope

The elasticity solver now runs a fixed-density 2D Q1 reference on imported ASCII Gmsh quadrilateral meshes. The current input contract is one named domain, linear quadrilateral cells, a named clamp boundary, a distinct named load boundary, constant isotropic material parameters, and uniform vertical traction on the selected load group. The clamp group receives zero displacement. The Python `gmsh-elasticity-reference` command validates the mesh and resolves boundary names to physical IDs before invoking deal.II.

MSH 2.2 and MSH 4.1 2×1 cantilever fixtures were each compared against the equivalent generated one-cell cantilever with Young's modulus 1, Poisson ratio 0.3, and downward unit traction on the right edge. Both formats match the generated result: 8 DoFs, compliance 13.520000000000051, applied vertical force −1, and relative solve residual 2.61e−15.

Focused verification passed: `elasticity_cantilever` (including both imported formats), plus command-line runs through `topd2 gmsh-elasticity-reference` for MSH 2.2 and 4.1.

## Limits and next steps

This is fixed-density response verification, not an optimization path or academic benchmark. It does not yet support triangles, higher-order or curved cells, multiple physical tags per entity, multiple materials, spatially varying material fields, nonuniform/vector traction fields, point loads, 3D import, or imported-mesh optimization. The inspector's broader element support does not imply elasticity solver support. Next add material-region and richer load contracts, then refactor optimization around compact active-cell mappings before exposing imported meshes to optimization.
