# Elasticity SAND initial-design screen

Custom initial density fields are now accepted for generated 2D plane-strain
elasticity `SAND_SQP` cantilever cases. The supplied field must have one value
per design cell, stay within the density bounds, and satisfy the volume limit.
Leaving `optimization.initial_design_file` unset retains the uniform maximum-
volume start. The optimizer and case runner now initialize both the density
block and the displacement states from the same supplied field.

This screen compares two structured, feasible 8×4 fields with the existing
uniform start. The stripe fields vary between 0.3 and 0.5 and have mean 0.4.
All runs use one thread and a 4 GiB memory cap.

## Two-load weighted compliance

| Initial density | Stop | Updates | Weighted compliance | Volume | Stationarity | Max PDE residual |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Uniform 0.4 | Feasible and stationary | 232 | 21.071197 → 7.071873 | 0.400000 | 2.7432e−7 | 1.62e−15 |
| x stripes | Feasible and stationary | 285 | 21.270458 → 6.806268 | 0.400000 | 5.1784e−7 | 2.91e−15 |
| y stripes | Feasible and stationary | 250 | 19.016974 → 6.969353 | 0.400000 | 8.9945e−7 | 2.18e−15 |

The x- and y-stripe final SAND responses independently match the per-load
NAND reanalyses within 1.64e−14 and 2.90e−14 relative, respectively. Each
start reaches the configured stationarity stop. Their different final
objectives show the expected start dependence; this small mesh is not a
global-optimum or topology-quality qualification.

## KS stress-constrained compliance

| Initial density | Stop | Updates | Final compliance | Volume | KS stress residual | Stationarity | Max PDE residual |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Uniform 0.4 | Feasible and stationary | 1,679 | 9.870476 | 0.400000 | 2.00e−8 | 7.679e−7 | 1.60e−15 |
| x stripes | Iteration limit | 2,000 cap | 9.870475 | 0.400000 | 2.33e−7 | 8.17e−3 | 9.34e−16 |
| y stripes | Line-search failure | 225 | 10.827046 | 0.395635 | 1.22e−1 | 5.039e3 | 3.11e−15 |

The x-striped run is close to stress feasibility but misses the stationarity
tolerance at the cap. The y-striped run remains infeasible and has a large
stationarity residual despite a small PDE residual. The stress pilot therefore
passes its KKT gate only from the uniform start in this screen; multi-start
robustness remains open. The low PDE residual confirms state feasibility, not
optimizer convergence.

## Archived runs

Each directory contains its case, structured initial-design JSON, staged CSV,
optimizer trace, history, timing, linear-solve data, density VTU, and preview.
The uniform baselines remain in the [two-load archive](../docs/assets/data/sand-elasticity-two-load-2d-8x4/serial/)
and [stress archive](../docs/assets/data/sand-elasticity-ks-stress-2d-8x4/serial/restart-1e8/).

- Two-load x stripes: [`case and trace`](../docs/assets/data/sand-elasticity-multistart-2d-8x4/two-load/x-stripes/)
- Two-load y stripes: [`case and trace`](../docs/assets/data/sand-elasticity-multistart-2d-8x4/two-load/y-stripes/)
- Stress x stripes: [`case and trace`](../docs/assets/data/sand-elasticity-multistart-2d-8x4/stress/x-stripes/)
- Stress y stripes: [`case and trace`](../docs/assets/data/sand-elasticity-multistart-2d-8x4/stress/y-stripes/)

These are single-mesh sensitivity experiments. They do not establish mesh
convergence or dense-system scale qualification. The current elasticity SAND
current caps are 128 design cells, 320 state DoFs per load, and 768
combined variables. See the [scale-probe report](sand-elasticity-scale-probes.md).
