# Registered optimizer capabilities

Generated from `Optimizers/optimizer_capabilities.json`. The maximum
inequality count includes one shared volume bound. The case validator
checks the selected physics, mesh, response combinations, material,
filter and solver. Run `topd2 validate CASE --explain` for a specific case.
The standalone reference adapters have separate limits.

| Optimizer | Formulation | Design | Max inequalities | Equalities | Dimensions |
|---|---|---|---:|---|---|
| OC | NAND | continuous_density | 1 | no | case dependent |
| MMA | NAND | continuous_density | 3 | no | case dependent |
| GCMMA | NAND | continuous_density | 1 | no | 2 |
| SAND_SQP | SAND | continuous_density | 2 | yes | 2 |
| ESO | NAND | binary_design | 1 | no | 2 |
| BESO | NAND | binary_design | 1 | no | 2 |
| BESO_CONNECTED | NAND | binary_design | 1 | no | 2 |

## Bounds and derivative inputs

The continuous lower bound comes from `optimization.minimum_density`.
Binary methods use objective sensitivities and cell volumes for ranking.
SAND adds state variables and equilibrium equalities. The Hessian column
indicates whether the caller must supply second derivatives.

| Method | Design bounds | Objective gradient | Constraint gradients | Hessian | Subproblem |
|---|---|---|---|---|---|
| OC | [minimum_density, 1] | yes | yes | no | volume multiplier bisection |
| MMA | [minimum_density, 1] | yes | yes | no | volume multiplier bisection or cyclic dual coordinate maximization |
| GCMMA | [minimum_density, 1] | yes | yes | no | volume multiplier bisection with objective conservativeness retries |
| SAND_SQP | [minimum_density, 1] | yes | yes | no | active-set quadratic program with KKT solves |
| ESO | {0, 1} | yes | yes | no | ranked removal with a cell budget |
| BESO | {0, 1} | yes | yes | no | ranked addition and removal with a cell budget |
| BESO_CONNECTED | {0, 1} | yes | yes | no | connectivity-preserving ranked cell exchanges |

## Inequality kinds

The list is the union over supported cases. Principal stress limits
use the specialized L-bracket path. The general cantilever accepts
one displacement and one von Mises limit alongside volume in 2D MMA.

- **OC** supports `volume`.
- **MMA** supports `volume`, `mean_temperature`, `ks_maximum_temperature`, `ks_maximum_von_mises_stress`, `displacement_projection`, `displacement_magnitude`, `ks_maximum_principal_stress`, `ks_minimum_principal_stress`.
- **GCMMA** supports `volume`.
- **SAND_SQP** supports `volume`, `mean_temperature`, `ks_maximum_von_mises_stress`.
- **ESO** supports `volume`.
- **BESO** supports `volume`.
- **BESO_CONNECTED** supports `volume`.

See the [method screen](optimizer-family-screen.md) for measured
continuous and binary results and [the SAND screen](method-mesh-screen.md)
for convergence limits.
