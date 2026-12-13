# Dense elasticity SAND globalization probes

The 16×8 single-load stationarity attempt used the BFGS magnitude reset at
1e8 but hit the configured 0.05 packed scaled-coordinate step radius on every
update. We held the case and reset threshold fixed and compared 0.25 and 0.5.
These radius probes use a 1,000-update cap, one CPU thread, the same initial design, and the 1e8 Hessian reset threshold.

| Radius | Stop / updates | Final compliance | Projected stationarity | PDE residual | Independent NAND gap | Hessian resets | Peak RSS |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.05 | Iteration limit / 999 | 3.64734 | 4.2431 | 4.81e−15 | 1.07e−14 | 31 | 75,352 KiB |
| 0.25 | Iteration limit / 999 | 3.42616 | 1.3047e−3 | 4.62e−15 | 5.91e−14 | 20 | 76,916 KiB |
| 0.5 | Iteration limit / 999 | 3.99525 | 2.1731 | 4.44e−15 | 4.47e−14 | 19 | 75,592 KiB |

The 0.25 radius substantially improves objective and stationarity over 0.05,
while 0.5 regresses both. None of the three runs passes the 1e−6 stationarity
gate. Extending the 0.25 / 1e8 run to a 2,000-update budget stops earlier at
update 1,714 with line-search failure and the same 1.30e−3 stationarity plateau. The 0.25 run's final QP step is approximately 5e−8, so a larger radius
alone does not finish convergence. Peak memory stays below 77 MiB. This radius comparison alone does not set the final BFGS reset policy; see the reset-threshold comparison below.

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
- [16×8, radius 0.25 and 1e6 reset](../docs/assets/data/sand-elasticity-trust-radius/16x8-radius025-reset1e6/)
- [16×8, radius 0.25 and 1e8 reset with 2,000-update budget](../docs/assets/data/sand-elasticity-trust-radius/16x8-radius025-reset1e8-2000/)
- [8×4 single load, radius 0.25 and 1e6 reset](../docs/assets/data/sand-elasticity-trust-radius/8x4-single-radius025-reset1e6/)
- [16×8, radius 0.5](../docs/assets/data/sand-elasticity-trust-radius/16x8-radius05/)
- [8×4 single-load, radius 0.25](../docs/assets/data/sand-elasticity-trust-radius/8x4-single-radius025/)
- [8×4 two-load, radius 0.25](../docs/assets/data/sand-elasticity-trust-radius/8x4-two-load-radius025/)


## BFGS reset-threshold comparison

With radius fixed at 0.25, reducing the Hessian-entry reset threshold from 1e8
to 1e6 lets the 16×8 single-load case stop feasible and stationary after 450
updates. Compliance is 3.16242, projected stationarity 4.735e−7, PDE residual
9.10e−15, and independent NAND gap 8.14e−14. There are 24 magnitude resets;
peak RSS is 77,060 KiB. This closes the 1e−6 stationarity gate on the 16×8
single-load tier.

The lower threshold is not suitable for every case. On the matched 8×4
single-load control, radius 0.25 plus threshold 1e6 stops at the 999-update
limit with compliance 6.04524 and stationarity 2.152e−2 after one reset. With
the 1e8 threshold, the same case stops feasible and stationary at update 80,
compliance 5.54481, stationarity 5.09e−8, and no reset. The two-load 8×4 case
never reaches either threshold and retains its 93-update stationary result.

| Case | Radius | Reset threshold | Stop / updates | Compliance | Stationarity |
| --- | ---: | ---: | --- | ---: | ---: |
| 16×8 single load | 0.25 | 1e8 | Iteration limit / 999 | 3.42616 | 1.30e−3 |
| 16×8 single load | 0.25 | 1e6 | Feasible and stationary / 450 | 3.16242 | 4.74e−7 |
| 8×4 single load | 0.25 | 1e8 | Feasible and stationary / 80 | 5.54481 | 5.09e−8 |
| 8×4 single load | 0.25 | 1e6 | Iteration limit / 999 | 6.04524 | 2.15e−2 |

The implementation therefore uses threshold 1e6 for unconstrained problems with
at least 400 packed variables and 1e8 otherwise; the stress-constrained pilot
retains 1e8 and radius 0.05. This is a measured tier-specific safeguard, not a
general globalization proof. The 16×8 two-load case and mesh-refined behavior
remain open.

## 16×8 two-load diagnostic

The current 0.25 radius and 1e6 reset threshold were also applied to the largest
packed multi-load tier. The 16×8 case has 740 variables and 612 PDE equalities.
The 100-update probe stops with weighted compliance 5.40652 and stationarity
12.06; extending it to 1,000 updates lowers compliance to 3.41933 and
stationarity to 4.958e−6, but does not meet the 1e−6 gate. Both load PDE residuals
are below 4.73e−15. Independent per-load NAND compliance gaps are 1.19e−13 and
3.12e−15. The run records five Hessian resets, maximum KKT dimension 1,375,
39,752,016 bytes of selected dense numeric payload, and 104,956 KiB peak RSS
under a 4 GiB cap. Both runs maintain feasible states and close independent per-load NAND checks; peak RSS for the extended run is 110,204 KiB and wall time is 35:29.57 under the 4 GiB cap. This is near-stationary evidence but not a convergence pass.

Archives: [100 updates](../docs/assets/data/sand-elasticity-trust-radius/16x8-two-load-radius025-100/), [1,000 updates](../docs/assets/data/sand-elasticity-trust-radius/16x8-two-load-radius025-1000/).


## 16×8 two-load warm-start convergence

The 999-update uniform-start run ended just above the 1e−6 gate at stationarity
4.958e−6. Its final density was then used as a structured initial design for a
new run on the same 16×8 mesh. The runner recomputed both displacement states
from the PDEs before optimization. The warm-start run stops feasible and
stationary after one update at stationarity 9.653e−7. Weighted compliance
changes from 3.41932948 to 3.41932937 at volume 0.4. PDE residuals are
8.90e−15 and 7.01e−15; independent NAND gaps are 8.10e−14 and 1.56e−15.
Peak RSS is 110,308 KiB, with 7.25 seconds wall time under the 4 GiB cap.

This closes the 16×8 two-load stationarity gate for a warm start while leaving
the uniform-start path nonstationary at its 999-update cap. The large-tier
result does not establish mesh convergence or broad initialization robustness.
Archive: [case, initial design, and full run record](../docs/assets/data/sand-elasticity-trust-radius/16x8-two-load-warmstart/).
