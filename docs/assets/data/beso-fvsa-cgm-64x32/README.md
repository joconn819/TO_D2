# 64×32 connected-BESO CGM-style finite-variation pilot

This archive adds 40-step warm-started Jacobi-PCG estimates for the same eight legal swaps used by the direct-reanalysis screen. Candidate states, the density-weighted filter, and optimizer updates are unchanged. CPU and CUDA design-kernel histories and candidate estimates are archived separately; PDE work remains host-side.

- `case.json`: reproducible input.
- `metrics.json`: estimator accuracy, trajectory, parity, and timing summary.
- `cpu/` and `cuda/`: optimization and linear-solve histories, candidate records, realized solids, and timing metadata.

The pilot samples only iteration 31. It improves sample ranking and mean error, but the relative residual reaches 0.0935 and it predicts the wrong sign for two small changes. It remains diagnostic-only. Multi-state and held-out validation are still required before changing BESO move ranking. The density-weighted sensitivity filter remains the preferred BESO reference; this pilot does not change that filter choice.
