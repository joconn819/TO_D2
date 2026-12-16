# Elastic plate cutout evolution

This pilot evolves the free circular cutout in a 2×1 plane strain plate.
The left edge is clamped and the right edge carries a downward unit traction;
the remaining exterior and embedded boundaries are traction free. The load
and clamp stay fixed as the cutout moves. Material has E=1 and ν=0.3.
The cut solve uses Q1, ghost penalty 0.5 and symmetric Nitsche enforcement
on the clamp.

For a traction free moving boundary, the continuum compliance shape
functional is −∫(σ:ε) Vₙ ds. The pilot projects this functional onto nodal
speeds, corrects sampled material area, redistances, and backtracks until
reanalysis decreases compliance. The estimate omits derivatives of the
discrete cut quadrature and ghost stabilization. A unit speed centered
difference gives −48.91 versus the predicted −49.94 (2.07% difference).

On the 65×33 background grid, three steps reduce compliance from 38.38165
to 38.21504. Sampled area drift is at most 0.000550. Independent body fitted
P1 reanalysis uses radial rings between the sampled hole and rectangular
outer boundary, with exact edge load integration. Four angular and radial
refinements confirm a decrease. At 256 angles and 64 rings, compliance
changes from 38.60200 to 38.38989; the final value is 0.46% above the cut
value. The two geometries and discretizations differ. This bounded pilot
does not establish convergence or support arbitrary cutout shapes.

Reproduce with a serialized build:

```sh
ulimit -v 4194304
python3 tools/cmake_build.py build/repo-serial --target implicit_elasticity_interface_evolution --parallel 1
build/repo-serial/verified-bin/implicit_elasticity_interface_evolution OUT.csv --conformal
ctest --test-dir build/repo-serial -R '^implicit_elasticity_interface_evolution$' --output-on-failure
```

The [history and resource trace](../docs/assets/data/elasticity-interface-evolution-20261216/)
record the bounded run.

## Cellwise conformal reanalysis

A second independent reference, `conformal_plate_cellwise_compliance`, triangulates the sampled cut cells directly via `Geometry/ConformalCutTriangulation2D.hpp` instead of using body-fitted radial rings. The sampled cut cells are cut by the interface, the resulting sub-cell polygons are triangulated, and the mesh is refined globally to level 0, 1, and 2. The same P1 plate problem (E=1, ν=0.3, clamped left edge, downward unit traction on the right edge, traction-free cutout) is solved on each level.

Measured on 2026-12-16 (see [run logs](../docs/assets/data/elasticity-interface-cellwise-20261216/)):

| cellwise_level | initial_compliance | compliance | cut_gap |
| --- | --- | --- | --- |
| 0 | 38.4260542844 | 38.2279792375 | 0.000338469953345 |
| 1 | 38.6475024049 | 38.4382099943 | 0.00583972630264 |
| 2 | 38.7130060786 | 38.5010083952 | 0.00748301631025 |

All cut_gap values are below the 2% gate, and compliance after < before at every level. The cellwise path agrees with the radial-ring conformal reanalysis that the cutout evolution decreases compliance.

Reproduce:

```sh
ulimit -v 4194304
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 DEAL_II_NUM_THREADS=1
build/repo-serial/projection-bin/implicit_elasticity_interface_evolution OUT.csv --conformal
```
