# Elasticity SAND KS stress inequality pilot

A generated 8×4 Q1 plane-strain cantilever now runs SAND_SQP with compliance, the volume limit, and one quadrature-sampled KS maximum von Mises upper bound. The stress constraint uses KS parameter 12, bound 1.75, and scale 1.75. Its full-space state and explicit density partials come from `ElasticitySANDOperator2D::evaluate_ks_maximum_von_mises`.

| Measure | Result |
| --- | ---: |
| Compliance | 20.769925 → 9.664616 |
| Volume fraction | 0.40000000000025 (limit 0.4) |
| KS stress | 1.706337 → 1.750000158 (bound 1.75) |
| Normalized final stress residual | 9.01e−8 |
| PDE residual infinity norm | 1.28e−15 |
| Independent NAND stress relative gap | 6.72e−15 |
| Updates / stop | 2,000-update cap / `iteration_limit` (reported iteration 1,999) |
| Projected stationarity | 3.52e−3 (tolerance 1e−6) |
| Full-space variables / equality rows | 122 / 90 |
| Maximum KKT dimension | 223 |
| Selected dense numeric payload estimate | 1,067,376 B |
| QP solves / QP time | 4,857 / 9.13 s |
| Equality Jacobians / state restoration | 0.84 s / 2.66 s |
| Optimization-call time | 14.13 s |

Per-iteration trace instrumentation exposed repeated insertion of predicted inequality rows. The active-set loop now rejects a response row already present, and the pilot records no more than two active response rows (volume and stress). A scale-relative BFGS curvature floor also prevents near-orthogonal secants from driving the line search immediately to a tiny step. With a 2,000-update budget, the run remains feasible, improves compliance to 9.664616, and reduces projected stationarity from about 1 to 3.52e−3. Its final stress agrees with a separate assembled NAND state solve. This is better fixed-budget progress, but it does not satisfy the 1e−6 stationarity gate; the maximum observed BFGS entry is still 1.19e16, and multiple starts plus a robust constrained convergence result remain open. The narrow case contract remains 2D Q1 plane-strain, SIMP, identity density mapping, Serial assembled direct solve, one load, and at most 32 design cells/128 state DoFs.

The payload estimate excludes vector arrays and allocator overhead. The full per-iteration trace is archived in [`docs/assets/data/sand-elasticity-ks-stress-2d-8x4/serial/`](../docs/assets/data/sand-elasticity-ks-stress-2d-8x4/serial/). The focused CTest pair is `sand_sqp_elasticity_ks_stress_case_run_serial` and `sand_sqp_elasticity_ks_stress_case_outputs_serial`.
