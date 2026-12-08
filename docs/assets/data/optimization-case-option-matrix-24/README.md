# 24-case optimization option matrix

This bounded suite is integration and backend-parity evidence, not a set of converged or academic reference results.

- 24 cases ran on CPU Serial.
- 22 cases ran with CUDA design kernels; the two `matrix_free_cpu` cases are Serial-only.
- All 22 cases that ran on both backends passed objective-history parity.
- The sweep completed in 28.9 seconds with an 8 GiB per-application memory cap.
- Four identity-mapping cases cover heat and elasticity in 2D and 3D.

`summary.json` records per-case settings, objective/volume/grayness summaries, history parity deltas, expected backend skips, and the memory cap. The `serial/` and `cuda/` directories retain each run's resolved configuration, optimization history, solver trace, timing, and final density VTU. Inputs remain in `cases/test-*.json` at the repository root.
