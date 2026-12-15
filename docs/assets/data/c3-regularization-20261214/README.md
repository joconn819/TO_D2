# Stage 2.C.3 regularization probes

Four-update, one-thread CPU Serial MMA probes use fixed SIMP p=3, robust projection beta=8, on-the-fly filtering and the same solver and grid as the existing phase-field screen. The regularization weight is 0.08 when enabled. All runs use a 4 GiB address-space cap.

| Run | Final objective | Max true residual | Peak RSS MiB | Wall s | Residual gate |
|---|---:|---:|---:|---:|---|
| c3-double_well-elasticity-2d | 114.2491 | 1.031e-08 | 210.2 | 122.7 | retry required |
| c3-double_well-elasticity-2d-residual-retry | 114.2491 | 5.432e-09 | 210.6 | 124.7 | pass |
| c3-double_well-elasticity-3d | 5.348932 | 9.933e-09 | 400.6 | 177.4 | pass |
| c3-double_well-heat-2d | 38.23764 | 5.132e-09 | 149.8 | 34.9 | pass |
| c3-double_well-heat-3d | 76.5542 | 7.879e-09 | 123.2 | 102.8 | pass |
| c3-gradient-elasticity-2d | 114.2422 | 1.022e-08 | 210.5 | 124.3 | retry required |
| c3-gradient-elasticity-2d-residual-retry | 114.2422 | 5.294e-09 | 210.1 | 124.8 | pass |
| c3-gradient-elasticity-3d | 5.415192 | 9.778e-09 | 400.9 | 178.5 | pass |
| c3-gradient-heat-2d | 38.1494 | 5.132e-09 | 149.8 | 34.4 | pass |
| c3-gradient-heat-3d | 76.56507 | 8.982e-09 | 123.2 | 102.2 | pass |
| c3-none-elasticity-2d | 114.1937 | 9.993e-09 | 210.4 | 122.4 | pass |
| c3-none-elasticity-3d | 5.341483 | 9.844e-09 | 400.9 | 175.4 | pass |
| c3-none-heat-2d | 38.14162 | 5.132e-09 | 149.5 | 34.4 | pass |
| c3-none-heat-3d | 76.54908 | 8.687e-09 | 122.6 | 99.6 | pass |

All runs stopped at the four-update cap and maintained volume 0.4. The two 2D elasticity first attempts exceeded the 1e−8 recomputed residual gate. Their retries use a requested 5e−9 solver tolerance and pass. Objective values include different regularization terms and cannot rank topology quality. These probes establish switch coverage only.

Run each input in `cases/c3-regularization/` sequentially with `tools/scale_runner.py run CASE --executable build/repo-serial/topd2 --run-id NAME --tier large_cpu --output-dir FRESH/NAME --output-cadence optimization_only --manifest-output FRESH/NAME/scale-manifest.json`. Set `ulimit -v 4194304` and `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 DEAL_II_NUM_THREADS=1`. Manifests include executable hashes and recorded source state. Raw manifests, resolved cases, histories, timing and GNU time logs are archived here.
