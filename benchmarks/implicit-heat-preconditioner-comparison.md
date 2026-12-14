# SSOR and Jacobi on sampled cut heat systems

This matched fixed-density comparison runs SSOR(ω=1.4) and Jacobi on all twelve sampled-ellipse cases at 64×64, 96×96, 128×128, and 192×192. Geometry, density, source, Nitsche penalty, ghost penalty, and CG tolerance are identical. The case file selects `implicit_heat_reference.preconditioner`; solver output reports setup and linear solve time separately. All runs are Serial, zero-update reference solves.

The configured deal.II native `SparseMatrix` preconditioner API does not provide incomplete Cholesky, so Jacobi is the available family comparison in this path.

| Grid | Max CG, SSOR | Max CG, Jacobi | Mean setup µs, SSOR / Jacobi | Mean solve ms, SSOR / Jacobi | Mean process wall s, SSOR / Jacobi |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 64×64 | 33 | 104 | 10.0 / 1.7 | 1.10 / 1.63 | 0.275 / 0.272 |
| 96×96 | 41 | 143 | 17.0 / 2.3 | 2.17 / 2.42 | 0.297 / 0.298 |
| 128×128 | 50 | 192 | 22.0 / 1.8 | 3.94 / 4.81 | 0.320 / 0.323 |
| 192×192 | 70 | 287 | 51.0 / 1.6 | 11.43 / 11.06 | 0.401 / 0.399 |

Jacobi setup is cheaper, but its worst-placement iteration count is 3.2–4.1× SSOR's. Per-solve timing varies: SSOR is faster on the three smaller grids, while Jacobi's mean solve time is slightly lower at 192×192. End-to-end wall times overlap at every size, since assembly and process startup dominate these short solves. No consistent runtime advantage appears, and SSOR remains the default with ω=1.4.

All 24 runs have nonempty cut quadrature. The maximum relative algebraic residual is 3.23e−14 and heat-balance error is 2.90e−13. This is fixed-density heat evidence; it does not qualify preconditioning for the SAND KKT system. The run records and case files are in [`docs/assets/data/implicit-heat-preconditioner-comparison/`](../docs/assets/data/implicit-heat-preconditioner-comparison/). Reproduce a case with its README command.
