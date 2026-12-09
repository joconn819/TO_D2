# Stage 2.C.3: OC versus MMA on 3D RAMP continuation

This matched CPU screen changes only the optimizer in the 64×32×32 elasticity continuation: OC versus MMA. Both cases use assembled CGJacobi, robust three-field projection (`beta=8`), phase-field regularization (weight `0.08`), on-the-fly filtering, volume `0.4`, move limit `0.1`, and RAMP `q=0→2.4` over 12 updates followed by eight updates at `q=2.4`. Both ran under the 8 GiB `large_cpu` cap with `OMP_NUM_THREADS=1`, `DEAL_II_NUM_THREADS=1`, and `KOKKOS_NUM_THREADS=1`; GNU time reports 99% average CPU for the OC run.

## Results

| Optimizer | Updates / stop reason | Initial → final objective | Volume | Gray fraction | Final design change | Mean state iterations (range) | Max true residual | Preconditioner setup / apply | Wall time | Peak RSS |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| MMA | 20 / iteration limit | 1.870715 → 0.248502 | 0.400 | 0.169189 | 0.100 | 447.10 (396–531) | 9.888e-9 | 0.00021 / 15.03 s | 755.53 s | 419,549,184 B |
| OC | 20 / iteration limit | 1.870715 → 0.250395 | 0.400 | 0.172241 | 0.100 | 442.78 (393–541) | 9.983e-9 | 0.00021 / 14.79 s | 750.47 s | 417,021,952 B |

Both maintained the volume target and pass all recomputed residual checks. At the final common RAMP value, OC's compliance is 0.76% higher and its gray fraction is 0.003052 higher than MMA's. Wall time differs by less than 1%, and peak RSS differs by 0.6%. Both hit the configured move limit on every update and stopped at the 20-update cap, not at a convergence tolerance.

These runs compare two feasible optimizer implementations on this one fixed-budget problem. They do not establish a general ranking, convergence speed, or final topology quality. Objective values during continuation are evaluated under changing RAMP parameters, so the intermediate trajectory is not a same-model monotonicity test.

## Archive and reproduction

The OC case, manifest, optimization history, linear-solve trace, timing, application logs, and GNU time report are in [`docs/assets/data/scale-option-probes-c3/ramp-continuation-20-oc/elasticity-3d/`](../docs/assets/data/scale-option-probes-c3/ramp-continuation-20-oc/elasticity-3d/). The matched MMA artifacts are under [`ramp-continuation-20/elasticity-3d/`](../docs/assets/data/scale-option-probes-c3/ramp-continuation-20/elasticity-3d/).

Reproduce with `OMP_NUM_THREADS=1 DEAL_II_NUM_THREADS=1 KOKKOS_NUM_THREADS=1 python3 tools/scale_runner.py run cases/c3-ramp-continuation-20-oc-elasticity-3d.json --executable build/repo-serial/topd2 --run-id c3-ramp-continuation-20-oc-elasticity-3d --tier large_cpu --output-cadence optimization_only`.

## Next

Continue matched optimizer/material screens on additional compatible cases, then address the move-limit-bound stopping behavior before calling any run converged. The 60-update RAMP case and its OC/MMA/CGSSOR comparisons remain fixed-budget evidence.
