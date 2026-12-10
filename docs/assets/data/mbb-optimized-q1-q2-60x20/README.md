# Matched optimized half-MBB Q1/Q2 fields

Both degree runs use the same 60×20 design grid, 3×1 domain, point load, symmetry support, roller, volume, SIMP law, physical filter radius, OC update, direct CPU Serial solver, and 0.01 change stop. Q1 stops at update 126 with compliance 218.800508; Q2 stops at update 205 with compliance 226.610287. Peak RSS is 102.7 MiB and maximum recomputed residual is 4.58e-12.

The Q1 result matches the archived Top88 comparison. A standalone NumPy/SciPy Q2 SIMP/OC trajectory independently reaches the change stop at 165 updates with compliance 225.9780 (0.279% below the application), the same 0.5 physical volume, and 114,072 KiB peak RSS. Its threshold component count differs, and this is an independent numerical check rather than a published Q2 reference. The Q1-designed thresholded solid now has matched Q1/Q2 plane-stress reanalyses using the same 606-cell mask through 240×80 analysis cells. See the [thresholded-solid report](../../../../benchmarks/mbb-threshold-solid-60x20.md) and the [solid comparison archive](../mbb-threshold-solid-60x20/README.md). The case and all response, density, solver, and resource artifacts are in `q1/` and `q2/`; the independent trajectory and field comparison are in `q2/independent-oc/`.

See [`benchmarks/mbb-optimized-q1-q2-60x20.md`](../../../../benchmarks/mbb-optimized-q1-q2-60x20.md).
