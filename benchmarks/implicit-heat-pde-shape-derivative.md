# Fixed-density implicit heat compliance shape derivative

The sampled cut-heat density solve now reports two Hadamard flux estimates for compliance under homogeneous embedded Dirichlet data. The raw version squares the finite-element normal gradient. The preferred Nitsche-consistent version first recovers the normal derivative as `∂n u − γ/h (u−g)` using the symmetric-Nitsche numerical flux, then squares it. Both estimates are projected to row-major level-set nodes with bilinear basis weights. The fields are `compliance_raw_flux_hadamard_estimate` / `compliance_raw_flux_hadamard_nodal_weights` and `compliance_nitsche_flux_hadamard_estimate` / `compliance_nitsche_flux_hadamard_nodal_weights`.

A constant-property disk gives an analytic reference. For `−k Δu=q`, `u=0` on a radius-`R` circle, and `J=∫Ω q u`, the exact compliance is `q² π R⁴/(8k)` and the unit outward-speed derivative is `q² π R³/(2k)`. The benchmark uses `R=0.57`, `q=4`, `ρ=0.65`, SIMP exponent 3, conductivity floor 0.02, and 129×129, 257×257, and 513×513 background nodes.

| Background nodes | DoFs | Raw flux estimate (relative error) | Nitsche flux estimate (relative error) | Nitsche nodal prediction error vs centered FD | Unit-speed centered FD error |
|---|---:|---:|---:|---:|---:|
| 129×129 | 4,472 | 15.17268 (5.75%) | 16.09498 (0.0178%) | 0.0104% | 0.0067% |
| 257×257 | 17,302 | 15.63816 (2.86%) | 16.09712 (0.0044%) | 0.0028% | 0.0019% |
| 513×513 | 68,056 | 15.86986 (1.42%) | 16.09766 (0.0011%) | 0.0007% | 0.0004% |

For speed `1+0.3 cos(θ)`, the exact disk derivative equals the constant-speed value because the angular term integrates to zero. The Nitsche nodal prediction differs from centered FD by `1.04e−4`, `2.83e−5`, and `7.07e−6` at the three resolutions. A higher-frequency `1+0.3 cos(4θ)` mode gives `6.67e−5` relative error at 129×129 and `4.55e−6` at 513×513. Constant outward-speed centered differences use `ε=0.5h`; at 513×513 they agree with the analytic derivative within `3.83e−6` relative error.

At 129×129, the Nitsche nodal prediction remains within `1.3e−4` relative error of centered FD when the Nitsche penalty changes from 5 to 20 or the ghost penalty changes from 0 to 1.0. The raw-gradient predictions have 2.3–6.5% error across those checks. This supports the Nitsche-flux recovery over the raw gradient for these fixtures. The formula still does not differentiate the discrete cut quadrature or ghost-penalty matrix, so it is not an exact discrete gradient or optimizer qualification.

All residuals remain below `3.60e−14`, and heat-balance errors below `3.60e−14`. The expanded 513×513 run evaluates 13 fixed-density states in 20.90 s and peaks at 398.5 MiB under a 4 GiB process limit. Raw measurements are archived in [`docs/assets/data/implicit-heat-pde-shape-derivative/`](../docs/assets/data/implicit-heat-pde-shape-derivative/).

Reproduce with the serialized build:

```sh
cmake -S . -B build/repo-serial
python3 tools/cmake_build.py build/repo-serial --target implicit_heat_circle_shape_derivative --parallel 1
build/repo-serial/implicit_heat_circle_shape_derivative 513
```

This is a fixed-density circle check for heat only. It does not run interface evolution or optimization and does not change the SAND KKT preconditioner.

## Ellipse screen

The `ellipse` mode of `implicit_heat_circle_shape_derivative` checks an
off-center ellipse with semiaxes 0.65 and 0.38. Its exact compliance is
q²πab / [4k(1/a² + 1/b²)]; the uniform level-set dilation used here has
derivative 4J. Nitsche flux predictions are compared to centered differences
for dilation and a fourfold modulation. Relative gaps at 129 nodes are
3.76e−4 and 5.37e−4; at 257 nodes they are 1.60e−4 and 1.38e−4.
The [logs](../docs/assets/data/implicit-heat-ellipse-shape-20261216/) record
residuals below 9e−15. These are flux estimates, not exact derivatives of the
discrete cut and ghost-penalty operators.

Run `implicit_heat_circle_shape_derivative 129 10 0.5 ellipse` (or 257 nodes).

The exact derivative for both tested speeds is 4J. On the ellipse the
squared normal gradient times the speed and line element reduces to a
constant times `(cos²θ/a² + sin²θ/b²)(1 + 0.3 cos(4θ))` for the modulated
case. The fourth harmonic integrates to zero. The updated benchmark checks
both the flux and centered difference against this analytic derivative.
At 257 nodes the largest flux error is 6.37e−5 and the largest centered
difference error is 2.02e−4. The
[analytic checks](../docs/assets/data/implicit-holes-conformal-20261216/)
include the 65, 129 and 257 node runs.
