# Chebyshev preconditioning for the 192×192 sampled cut-heat operator

## Scope

This compares Chebyshev preconditioning with the current SSOR(ω=1.4) default on the fixed-density sampled-ellipse heat reference. It is the Stage 7.A.2 scalable-preconditioner screen. It does not exercise the elasticity SAND KKT system.

Three 192×192 placements use the same density (0.65), source (4.0), Q1 cut operator, Nitsche/ghost settings, and executable. SSOR(ω=1.4), Chebyshev degree 6, and degree 8 were each run five times per placement. CG counts and residuals were deterministic across repetitions. Timing values below are medians of the five runs.

## Results

| Center offset | SSOR CG / solve / process | Chebyshev 6 CG / solve / process | Chebyshev 8 CG / solve / process |
| --- | ---: | ---: | ---: |
| (0.000, 0.000) | 70 / 11.438 ms / 0.398 s | 46 / 10.711 ms / 0.399 s | 38 / 11.152 ms / 0.397 s |
| (0.025, 0.025) | 70 / 11.149 ms / 0.398 s | 46 / 10.903 ms / 0.398 s | 38 / 11.460 ms / 0.396 s |
| (0.037, 0.037) | 70 / 11.423 ms / 0.400 s | 67 / 14.824 ms / 0.399 s | 57 / 16.681 ms / 0.402 s |

Preconditioner setup medians are approximately 0.04–0.05 ms for all three choices. The process timing includes Python case loading and staging; differences of a few milliseconds are within its observed run-to-run spread. Chebyshev degree 8 reduces outer CG iterations by 46% on the first two placements and 19% on the third, but its measured linear solve is slower on the most severe cut and has no consistent wall-time gain. Degree 6 is similarly mixed. This trades fewer outer iterations for more operator applications per preconditioner application; no runtime improvement is established.

All 45 runs have no empty intersected-cell quadrature. The minimum represented cut fraction is 5.481e−6. Maximum algebraic residual is 3.54e−15 and maximum relative heat-balance error is 2.66e−13. Compliance and generated heat match between methods to floating-point roundoff.

## Decision

Chebyshev is available as an explicit option for the sampled fixed-density reference, with a configurable degree from 1 through 12. Keep SSOR(ω=1.4) as the default: the iteration reduction alone does not produce a measured solve-time benefit, and the severe-cut placement is slower with Chebyshev. Broader cut placements or meshes may justify another comparison. The SAND KKT preconditioner remains unchanged; its late-state failure still needs an exact production-QP snapshot for a fair replay.

The nine replay cases, shared level-set inputs, and all timing samples are in [`docs/assets/data/implicit-heat-chebyshev-comparison/`](../docs/assets/data/implicit-heat-chebyshev-comparison/).
