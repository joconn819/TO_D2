# Fixed-density implicit heat compliance shape derivative

The sampled cut-heat density solve now reports a continuum Hadamard flux estimate for compliance under homogeneous embedded Dirichlet data. It evaluates `k (∂u/∂n)²` on the immersed boundary and projects the integrand to the row-major level-set nodes with bilinear basis weights. The estimate is available as `compliance_hadamard_derivative_estimate` and `compliance_hadamard_nodal_weights`; the latter can be dotted with a nodal outward-speed field.

A constant-property disk gives an analytic reference. For `−k Δu=q`, `u=0` on a radius-`R` circle, and `J=∫Ω q u`, the exact compliance is `q² π R⁴/(8k)` and the unit outward-speed derivative is `q² π R³/(2k)`. The benchmark uses `R=0.57`, `q=4`, `ρ=0.65`, SIMP exponent 3, conductivity floor 0.02, and 129×129, 257×257, and 513×513 background nodes.

| Background nodes | DoFs | Flux estimate | Relative flux error | Nonuniform nodal prediction error vs centered FD | Unit-speed centered FD error |
|---|---:|---:|---:|---:|---:|
| 129×129 | 4,472 | 15.17268 | 5.75% | 6.11% | 0.0067% |
| 257×257 | 17,302 | 15.63816 | 2.86% | 2.95% | 0.0019% |
| 513×513 | 68,056 | 15.86986 | 1.42% | 1.44% | 0.0004% |

The nonuniform speed is `1+0.3 cos(θ)`. Its exact disk derivative equals the constant-speed value because the angular term integrates to zero. The centered finite difference uses `ε=0.5h`; it agrees with the analytic derivative within `3.83e−6` relative error at 513×513. The flux estimate and its nodal directional prediction approach the finite-difference response under refinement, but still differ by 1.4% at 513×513. The implemented term is a continuum boundary-flux estimate: it does not differentiate the discrete Nitsche or ghost-penalty operators. It should not be treated as an exact discrete gradient on a fixed coarse mesh or as optimizer-ready qualification.

All residuals remain below `3.60e−14`, and heat-balance errors below `3.60e−14`. The 513×513 run evaluates 11 fixed-density states in 17.68 s and peaks at 306.4 MiB under a 4 GiB process limit. Raw measurements are archived in [`docs/assets/data/implicit-heat-pde-shape-derivative/`](../docs/assets/data/implicit-heat-pde-shape-derivative/).

Reproduce with the serialized build:

```sh
cmake -S . -B build/repo-serial
python3 tools/cmake_build.py build/repo-serial --target implicit_heat_circle_shape_derivative --parallel 1
build/repo-serial/implicit_heat_circle_shape_derivative 513
```

This is a fixed-density circle check for heat only. It does not run interface evolution or optimization and does not change the SAND KKT preconditioner.
