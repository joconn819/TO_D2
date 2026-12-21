# Registered optimizer capabilities

Generated from `Optimizers/optimizer_capabilities.json`. These are
upper bounds; case validation also checks physics, geometry, material,
filter and solver restrictions. Run `topd2 validate CASE --explain`
for the selected case. Standalone implicit pilots have separate limits.

| Optimizer | Formulation | Design | Inequalities | Equality | Dimensions |
|---|---|---|---|---|---|
| OC | NAND | continuous_density | volume | no | case dependent |
| MMA | NAND | continuous_density | volume, mean_temperature, ks_maximum_temperature, ks_maximum_von_mises_stress, displacement_projection | no | case dependent |
| GCMMA | NAND | continuous_density | volume | no | 2 |
| SAND_SQP | SAND | continuous_density | volume, mean_temperature, ks_maximum_von_mises_stress | yes | 2 |
| ESO | NAND | binary_design | volume | no | 2 |
| BESO | NAND | binary_design | volume | no | 2 |
| BESO_CONNECTED | NAND | binary_design | volume | no | 2 |

All registered optimizers require objective gradients. Trust-region
and interior-point adapters are not registered. SAND size limits
and binary material restrictions are enforced by the case validator.

See the [method screen](optimizer-family-screen.md) for measured
continuous and binary results and [the SAND screen](method-mesh-screen.md)
for convergence limits.
