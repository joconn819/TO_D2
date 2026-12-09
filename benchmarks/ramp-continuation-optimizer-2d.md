# Stage 2.C.3: OC versus MMA on 2D elasticity RAMP continuation

This matched CPU screen extends the RAMP OC/MMA comparison to the 512×256 elasticity cantilever. The MMA baseline and OC run share the same case except for the optimizer: assembled CGJacobi, robust three-field projection (`beta=8`), phase-field regularization (weight `0.08`), on-the-fly filtering, volume `0.4`, move limit `0.1`, and RAMP `q=0→2.4` over 12 updates then held for eight. Both ran under the 8 GiB `large_cpu` cap with OMP, deal.II, and Kokkos thread limits set to one.

## Results

| Optimizer | Updates / stop reason | Initial → final objective | Volume | Gray fraction | Final design change | Mean state iterations (range) | Max true residual | Preconditioner apply | Wall time | Peak RSS |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| MMA | 20 / iteration limit | 53.065596 → 3.677990 | 0.400 | 0.029556 | 0.100 | 1,714.54 (967–2,038) | 9.989e-9 | 402.62 s | 704.90 s | 219,627,520 B |
| OC | 20 / iteration limit | 53.065596 → 3.770095 | 0.400 | 0.026520 | 0.100 | 1,774.98 (967–2,030) | 9.989e-9 | 415.83 s | 725.36 s | 215,453,696 B |

Both runs completed all 41 state evaluations, maintained the target volume, and passed recomputed residual checks. OC's final compliance is 2.50% higher while gray fraction is 0.003036 lower than MMA's. OC used 2.9% more wall time and 1.9% less peak RSS. Both hit the configured 0.1 move limit on every update and stopped at the fixed iteration cap.

This second grid shows a tradeoff that differs from the 3D RAMP comparison: MMA has the lower objective in both, but the grayness ordering changes across dimensions. These are fixed-budget optimizer screens, not convergence-speed or final-topology rankings.

## Archive and reproduction

OC inputs, manifest, history, solver trace, timing, logs, and GNU time output are archived under [`docs/assets/data/scale-option-probes-c3/ramp-continuation-20-oc/elasticity-2d/`](../docs/assets/data/scale-option-probes-c3/ramp-continuation-20-oc/elasticity-2d/). The matched MMA run is in [`ramp-continuation-20/elasticity-2d/`](../docs/assets/data/scale-option-probes-c3/ramp-continuation-20/elasticity-2d/).

Reproduce with `OMP_NUM_THREADS=1 DEAL_II_NUM_THREADS=1 KOKKOS_NUM_THREADS=1 python3 tools/scale_runner.py run cases/c3-ramp-continuation-20-oc-elasticity-2d.json --executable build/repo-serial/topd2 --run-id c3-ramp-continuation-20-oc-elasticity-2d --tier large_cpu --output-cadence optimization_only`.

## Next

Use the cross-grid optimizer results as fixed-budget evidence. The next convergence diagnostic should test the same MMA/RAMP/projection/regularization stack on a routine 80×40 case with an explicit change tolerance, then add update-bound and stationarity diagnostics before changing the stopping rule.
