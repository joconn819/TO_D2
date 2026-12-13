# Elasticity SAND dense scale probes

After the 8×4 integration and multi-start checks, the dense elasticity SAND
preflight now admits up to 128 design cells, 320 state DoFs per load, and 768
combined design/state variables. This report records fixed-budget probes at
8×8 and 16×8. Each run uses one thread and a 4 GiB memory limit; GNU `time`
records peak resident set size. The update caps are intentionally too small to
claim convergence.

| Mesh / load count | Updates | Variables / equalities | Max KKT dimension | Selected dense payload | Peak RSS | PDE residual | Independent NAND gap |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 8×8 · one load | 5 | 226 / 162 | 389 | 3,332,592 B | 66,736 KiB | 4.87e−15 | 1.65e−14 |
| 8×8 · two loads | 5 | 388 / 324 | 713 | 10,763,856 B | 72,148 KiB | 6.80e−15 | 5.30e−14 weighted |
| 16×8 · one load | 5 | 434 / 306 | 741 | 12,103,664 B | 73,876 KiB | 3.85e−15 | 2.91e−15 |
| 16×8 · two loads | 1 | 740 / 612 | 1,353 | 38,791,760 B | 104,404 KiB | 5.04e−15 | 6.85e−15 weighted |

All four runs stop at their configured iteration limit with large projected
stationarity. They verify assembly, dense-system sizing, memory use, and final
state reanalysis at the next mesh tiers; they are not optimizer convergence or
topology-quality results. The selected dense payload estimate excludes vector
storage, inequality Jacobians, and allocator overhead. At 16×8 with two loads,
the packed variable count is 740, close to the retained 768-variable ceiling.

## Archived probes

Each directory contains its case, optimizer trace, history, timing, GNU time
log, final density, and preview:

- [8×8 · one load](../docs/assets/data/sand-elasticity-scale-probes/8x8-single/)
- [8×8 · two loads](../docs/assets/data/sand-elasticity-scale-probes/8x8-two-load/)
- [16×8 · one load](../docs/assets/data/sand-elasticity-scale-probes/16x8-single/)
- [16×8 · two loads](../docs/assets/data/sand-elasticity-scale-probes/16x8-two-load/)

This advances the measured dense envelope through a 16×8 structured Q1 tier.
The common large tier, mesh convergence, and a sparse, block, or matrix-free KKT
method remain open. A longer 16×8 single-load run subsequently passes stationarity
with tier-specific BFGS reset and trust-radius settings; see the [globalization
comparison](sand-elasticity-trust-radius.md).


## 16×8 single-load stationarity attempt

The five-update 16×8 probe established that the dense system fits comfortably in
the measured memory envelope, so a 1,000-update attempt was run to assess
stationarity. The baseline stopped after 394 updates with a line-search failure.
It reduced compliance from 21.5824 to 4.69154, retained a PDE residual of
4.22e−15, and matched independent NAND compliance within 4.17e−15. Projected
stationarity was 1.50e5. The Hessian reached 9.75e9 before machine-precision
steps; peak RSS was 74,764 KiB.

A controlled run enabled the existing 1e8 BFGS magnitude reset for this
unconstrained case. It reached the 999-update limit, with compliance 3.64734,
PDE residual 4.81e−15, independent NAND gap 1.07e−14, projected stationarity
4.24, and 31 magnitude resets. Peak RSS was 75,352 KiB. The reset avoids the
baseline line-search stop and improves compliance, but it does not establish
stationary convergence. Both runs maintain feasible PDE states.

| Run | Updates / stop | Stationarity | Max Hessian entry | Resets | Peak RSS |
| --- | ---: | ---: | ---: | ---: | ---: |
| Baseline | 394 · line-search failure | 1.50e5 | 9.75e9 | 0 magnitude | 74,764 KiB |
| BFGS reset at 1e8 | 999 · iteration limit | 4.24 | 2.75e9 | 31 magnitude | 75,352 KiB |

Archives: [baseline](../docs/assets/data/sand-elasticity-scale-probes/16x8-single-stationarity-baseline/),
[reset probe](../docs/assets/data/sand-elasticity-scale-probes/16x8-single-hessian-reset/).
The thresholded run is diagnostic, not a converged reference. The dense measured
envelope remains bounded; convergence at 16×8, mesh refinement, and a common
large tier remain open.


A subsequent 100-update 16×8 two-load run with radius 0.25 and a 1e6 reset
threshold reduces weighted compliance to 5.40652 while preserving both PDE
blocks below 4.73e−15 and matching each independent NAND response within
1.2e−13. It stops at the update cap with stationarity 12.06. The selected
payload is 39.75 MB, max KKT dimension 1,375, and peak RSS 104,956 KiB. See the
[globalization and multi-load report](sand-elasticity-trust-radius.md).
