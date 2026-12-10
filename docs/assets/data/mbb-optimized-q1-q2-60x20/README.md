# Matched optimized half-MBB Q1/Q2 fields

Both degree runs use the same 60×20 design grid, 3×1 domain, point load, symmetry support, roller, volume, SIMP law, physical filter radius, OC update, direct CPU Serial solver, and 0.01 change stop. Q1 stops at update 126 with compliance 218.800508; Q2 stops at update 205 with compliance 226.610287. Peak RSS is 102.7 MiB and maximum recomputed residual is 4.58e-12.

The Q1 result matches the archived Top88 comparison. Q2 does not yet have an independent reference. The Q1 thresholded field now has an initial half-MBB-specific, plane-stress solid reanalysis. See the [thresholded-solid report](../../../../benchmarks/mbb-threshold-solid-60x20.md). The Q1 case runner now exports a watertight STL and records independent plane-stress solid reanalysis. Q2 solid comparison remains open. The case and all response, density, solver, and resource artifacts are in `q1/` and `q2/`.

See [`benchmarks/mbb-optimized-q1-q2-60x20.md`](../../../../benchmarks/mbb-optimized-q1-q2-60x20.md).
