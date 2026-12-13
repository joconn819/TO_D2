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
The common large tier, mesh convergence, stationarity at these sizes, and the
choice of a sparse, block, or matrix-free KKT method remain open.
