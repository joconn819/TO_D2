# Stage 6.A.2: elasticity SAND Jacobian actions

The elasticity SAND state and design Jacobian-vector actions now have centered finite-difference checks, and both Jacobian-transpose identities are checked by dot products. The test uses two generated Q1 plane-strain meshes and two distinct nonzero displacement states on each mesh:

| Case | Mesh and domain | State | Load patch | State FD error | Design FD error | State transpose error | Design transpose error |
| --- | --- | --- | --- | ---: | ---: | ---: | ---: |
| 1 | 4×3, default 2×1 domain | A | Centered, width 0.31; patch clips across cell rows | 5.30e−12 | 1.54e−11 | 0 | 0 |
| 1 | 4×3, default 2×1 domain | B | Centered, width 0.31; patch clips across cell rows | 2.06e−12 | 8.22e−12 | 0 | 3.47e−18 |
| 2 | 3×2, shifted 3.1×1.3 domain | A | Center 0.37, width 0.42 | 1.28e−12 | 3.78e−12 | 3.33e−16 | 0 |
| 2 | 3×2, shifted 3.1×1.3 domain | B | Center 0.37, width 0.42 | 1.20e−11 | 2.09e−11 | 1.39e−16 | 2.17e−19 |

The checks use nonuniform physical density, independent directions, and centered perturbations of the residual while holding the other argument fixed. Direction vectors include constrained DoFs, so the clamped-row identity block is covered. The clipped traction is part of the residual load and cancels from both derivative checks.

Run the focused check with:

```sh
cmake --build build/repo-serial --target test_elasticity_sand --parallel 1
ctest --test-dir build/repo-serial --output-on-failure \
  -R '^elasticity_sand_jacobian_actions$'
```

A two-load operator check now uses distinct displacement states and named, non-proportional loads at nonuniform density. Per-load state/design residual finite-difference errors are 1.11e−11/1.82e−12 and 1.67e−11/1.41e−11; state/design transpose errors are at most 1.74e−18. An optimizer-level check now also verifies the packed weighted objective gradient (directional error 2.14e−13), stacked equality Jacobian (7.18e−11), zero cross-load state blocks, nonzero shared-density columns for both loads, and zero direct objective density gradient. Multiple-start behavior and scale qualification remain open. The separate NAND adjoint total-gradient check is recorded in [the KS stress report](elasticity-ks-stress-gradient.md). The elasticity SAND preflight now admits 128 design cells and 320 state DoFs per load, subject to the 768-variable combined cap; see the [scale-probe report](sand-elasticity-scale-probes.md).

## KS stress response partials

The operator also evaluates the sampled plane-strain von Mises KS response and its full-space partial derivatives. `displacement_gradient` is the derivative at fixed density; `density_gradient` is the explicit derivative at fixed displacement. It is not an adjoint-eliminated total density derivative. The response samples four QGauss(2) points per Q1 cell without quadrature weights, using the shared `Responses/ElasticityStress.hpp` constitutive and KS helpers.

For both displacement states on each mesh, centered directional finite differences with the other argument held fixed give:

| Mesh / state | KS state-partial relative error | KS explicit density-partial relative error | Samples |
| --- | ---: | ---: | ---: |
| 4×3, state A | 5.50e−7 | 9.04e−9 | 48 |
| 4×3, state B | 1.45e−8 | 4.03e−9 | 48 |
| 3×2, state A | 2.83e−9 | 7.74e−9 | 24 |
| 3×2, state B | 1.37e−9 | 1.76e−7 | 24 |

The state direction includes constrained DoFs; constrained components of the response partial are zero, matching the operator's homogeneous state convention. The SAND local response partials are now checked. The separate assembled NAND adjoint total density sensitivity used by MMA now passes its own directional finite-difference check on Q1/SIMP and Q2/RAMP cases; see [the gradient report](elasticity-ks-stress-gradient.md). Broader mesh and optimizer-level response-constraint checks remain open, as do response integration into SAND_SQP and scale qualification. The multi-load compliance optimizer callbacks and operator derivatives now have focused checks.
