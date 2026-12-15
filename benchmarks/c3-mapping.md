# Stage 2.C.3 density mapping coverage

The [probe archive](../docs/assets/data/c3-mapping-20261214/README.md)
contains 20 four-update runs covering identity, one-field sensitivity,
two-field density, and single projection at fixed and continued beta.
Each setting runs on the four large physics/dimension grids with MMA,
fixed SIMP and no regularization. The earlier
[robust projection screen](../docs/assets/data/scale-option-probes-c3/README.md)
supplies the robust mode.

All 20 runs maintained volume 0.4 and passed the 1e−8 recomputed residual
gate. Peak RSS was at most 401 MiB. The single-projection continuation
reached beta 8 after three updates. All runs stopped at the update cap.
These are switch checks and do not establish convergence or topology quality.

The archive README gives the commands and includes raw manifests and traces.
