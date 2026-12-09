# Routine 80×40 RAMP convergence and realization

This routine 2D CPU Serial cantilever uses the same high-cost design stack as the C3 continuation probes: MMA, assembled CGJacobi, robust three-field projection (`beta=8`), phase-field regularization (weight `0.08`), on-the-fly filtering, volume `0.4`, move limit `0.1`, and RAMP `q=0→2.4` over 12 updates. The run requested a maximum design-change tolerance of `0.01` with a 150-update cap. Force is applied over the centered 20% patch of the free end.

## Convergence result

The optimization stopped at update 92 with reason `change_tolerance`. Its final maximum change was `0.0027578`, below the `0.01` tolerance; the preceding update was `0.020186`. The final volume fraction was `0.4`, ersatz-material objective `4.0220579`, reported physical load-case compliance `3.5251055`, and gray fraction `0.0825`. Across 185 state evaluations, the maximum recomputed relative linear residual was `9.997e-9` against a `1e-8` tolerance. The optimization-only run took 12.95 s and peaked at 66,539,520 B RSS.

A normal-output repeat with threshold realization produced a byte-identical optimization history and stopped at the same update. It took 12.80 s and peaked at 68,931,584 B RSS. The threshold-0.5 realization retained 1,176 density cells and added 32 clamp/load attachment cells, for 1,208 cells total. The extruded STL is watertight and consistently oriented, has five boundary loops, 6,100 triangles, area `0.755`, and enclosed volume `0.03775`; the volume check differs by `2.13e-14` relative.

Independent solid-only plane-strain reanalysis used 3,044 DoFs and reports compliance `3.0263290`, maximum displacement `15.17022`, relative free residual `5.382e-10`, and relative vertical force imbalance `2.201e-12`. This response is for the thresholded solid and is distinct from the density optimization responses.

This verifies the current maximum-change stopping criterion on a routine grid. It does not show that the same criterion converges on high-cost grids: the 64×32×32 case remains move-bound after 60 updates, and the 512×256 matched OC/MMA cases stop at their fixed budgets.

## Archive and reproduction

- Optimization-only case, history, solve trace, timing, and manifest: [`docs/assets/data/scale-option-probes-c3/routine-80x40/optimization-only/`](../docs/assets/data/scale-option-probes-c3/routine-80x40/optimization-only/).
- Normal-output repeat, VTU, threshold realization, STL, solid reanalysis, and isometric preview: [`docs/assets/data/scale-option-probes-c3/routine-80x40/normal-output-realization/`](../docs/assets/data/scale-option-probes-c3/routine-80x40/normal-output-realization/).

Reproduce the optimization-only run with `OMP_NUM_THREADS=1 DEAL_II_NUM_THREADS=1 KOKKOS_NUM_THREADS=1 python3 tools/scale_runner.py run cases/c3-ramp-mma-80x40-elasticity-2d-convergence.json --executable build/repo-serial/topd2 --run-id c3-ramp-mma-80x40-elasticity-2d-convergence --tier routine --output-cadence optimization_only`.

## Next

Repeat a selected high-cost configuration with the same stopping criterion, retain its result even if it reaches the cap, and investigate update-bound or stationarity diagnostics before changing the convergence rule. The high-cost convergence and repeat gate remains open.
