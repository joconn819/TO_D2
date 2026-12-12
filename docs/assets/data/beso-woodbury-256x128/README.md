# Filtered BESO Woodbury refinement archive

This archive records the CPU Serial and CUDA-design-backend 256×128 connected-BESO diagnostic from [`benchmarks/beso-woodbury-256x128.md`](../../../../benchmarks/beso-woodbury-256x128.md).

- `case.json` is the run input; `cpu-resolved.json` and `cuda-resolved.json` record the effective settings.
- `cpu-optimization.json` and `cuda-optimization.json` contain the 24 sampled candidate estimates and direct reanalyses per backend.
- `cpu-history.csv` and `cuda-history.csv` show the normal optimizer trajectory; the CPU history is byte-identical to the archived filtered baseline.
- `cpu-density.vtu` and `cuda-density.vtu` contain the final design fields.
- `realized-solid.stl`, `realization.json`, and `solid-reanalysis.json` record the thresholded whole-cell body and independent response.
- `summary.json` and `topology-metrics.json` contain estimator accuracy, backend comparison, and geometric measures. Resource logs report maximum host RSS.

The density-weighted filter and ordinary move selection are unchanged. Woodbury remains diagnostic-only.
