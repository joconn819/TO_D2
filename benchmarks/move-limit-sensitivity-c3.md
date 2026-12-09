# Stage 2.C.3: 3D MMA move-limit sensitivity probe

This bounded CPU probe checks whether the maximum design change in the 64×32×32 elasticity RAMP continuation is controlled by MMA's configured move limit. It uses the same 20-update continuation schedule and all matching physics, projection, phase-field, filtering, and solver settings as the archived `move_limit=0.1` baseline; only the move limit changes to `0.05`.

## Results

| Move limit | Updates / stop reason | Initial → final ersatz compliance | Volume | Gray fraction | Final max design change | Wall time | Peak RSS | Maximum true linear residual |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.10 baseline | 20 / iteration limit | 1.870715 → 0.248502 | 0.400 | 0.169189 | 0.100 | 755.53 s | 419,549,184 B | 9.888e-9 |
| 0.05 probe | 20 / iteration limit | 1.870715 → 0.249431 | 0.400 | 0.169922 | 0.050 | 676.63 s | 421,355,520 B | 9.999e-9 |

Every update in both runs reached its configured move bound. Halving the bound halved the maximum update but did not satisfy the requested `0.01` tolerance; the 0.05 run still remained move-limited at update 20. Its final objective is 0.000929 (0.37%) higher and gray fraction is 0.000732 higher than the 0.10 baseline. This confirms that maximum design change is a move-cap-sensitive metric in these cases, but it does not identify why the optimizer continues to request larger updates or establish convergence.

The probe completed all 41 state evaluations with maximum recomputed relative residual below 1e-8. The process stayed under the 8 GiB `large_cpu` address-space cap and peaked at 421,355,520 B RSS. GNU time reports 300% CPU utilization. Although `OMP_NUM_THREADS=1` was set, `DEAL_II_NUM_THREADS` was not set, so this is a single-process memory diagnostic and its wall time is not a pinned single-thread comparison.

## Archive and next action

The exact case, scale manifest, optimization history, solver trace, timing, GNU time output, and application logs are in [`docs/assets/data/scale-option-probes-c3/move-limit-005/elasticity-3d/`](../docs/assets/data/scale-option-probes-c3/move-limit-005/elasticity-3d/). Reproduce with `python3 tools/scale_runner.py run cases/c3-ramp-continuation-20-mma-elasticity-3d-move-limit-005.json --executable build/repo-serial/topd2 --run-id c3-ramp-continuation-20-mma-elasticity-3d-move-limit-005 --tier large_cpu --output-cadence optimization_only`.

The next C3 probe changes only the linear solver to CGSSOR for the 20-update continuation. It will set both `OMP_NUM_THREADS=1` and `DEAL_II_NUM_THREADS=1`, record their values, and compare objective/history, residuals, iteration counts, timings, and memory against the CGJacobi continuation. Treat both as fixed-budget screens; the smaller move-limit probe does not close the convergence task.
