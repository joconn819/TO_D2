# Dense elasticity SAND trust-radius probe

The 16×8 single-load stationarity attempt used the BFGS magnitude reset at
1e8 but hit the configured 0.05 packed scaled-coordinate step radius on every
update. We held the case and reset threshold fixed and compared 0.25 and 0.5.
These probes use a 1,000-update cap, one CPU thread, and the same initial design.

| Radius | Stop / updates | Final compliance | Projected stationarity | PDE residual | Independent NAND gap | Hessian resets | Peak RSS |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.05 | Iteration limit / 999 | 3.64734 | 4.2431 | 4.81e−15 | 1.07e−14 | 31 | 75,352 KiB |
| 0.25 | Iteration limit / 999 | 3.42616 | 1.3047e−3 | 4.62e−15 | 5.91e−14 | 20 | 76,916 KiB |
| 0.5 | Iteration limit / 999 | 3.99525 | 2.1731 | 4.44e−15 | 4.47e−14 | 19 | 75,592 KiB |

The 0.25 radius substantially improves objective and stationarity over 0.05,
while 0.5 regresses both. None of the three runs passes the 1e−6 stationarity
gate. The 0.25 run's final QP step is approximately 5e−8, so a larger radius
alone does not finish convergence. Peak memory stays below 77 MiB. The dense
elasticity adapter now uses 0.25 for unconstrained runs while preserving 0.05
for the stress-constrained pilot.

The changed radius also improves both existing 8×4 regression cases:

| Case | Previous radius 0.05 | Radius 0.25 | Independent NAND gap |
| --- | --- | --- | ---: |
| Single load | 5.83200 · 225 updates | 5.54481 · 80 updates | 2.53e−14 |
| Weighted two load | 7.07187 · 232 updates | 6.68119 · 93 updates | 5.85e−15 |

Both radius-0.25 regressions stop feasible and stationary; PDE residuals are
2.06e−15 and 1.18e−15. The stress-constrained pilot retains the previously
qualified 0.05 radius. These results are optimizer diagnostics and coarse-grid
integration checks, not mesh convergence or large-tier qualification.

## Archived runs

- [16×8, reset baseline with radius 0.05](../docs/assets/data/sand-elasticity-scale-probes/16x8-single-hessian-reset/)
- [16×8, radius 0.25](../docs/assets/data/sand-elasticity-trust-radius/16x8-radius025/)
- [16×8, radius 0.5](../docs/assets/data/sand-elasticity-trust-radius/16x8-radius05/)
- [8×4 single-load, radius 0.25](../docs/assets/data/sand-elasticity-trust-radius/8x4-single-radius025/)
- [8×4 two-load, radius 0.25](../docs/assets/data/sand-elasticity-trust-radius/8x4-two-load-radius025/)
