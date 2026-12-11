# 3D Q1/Q2 solver-path comparison

Eight sequential CPU Serial fixed-density runs use identical 0.4 density fields and compare assembled `SparseDirectUMFPACK` with generic `matrix_free` `CGJacobi`. Each case archive contains resolved inputs, optimization summary, history, solve residuals, timing, and peak-RSS report. The directly assembled references are also archived in [`../3d-q1-q2-fixed-density/`](../3d-q1-q2-fixed-density/).

See [`summary.csv`](summary.csv), [`summary.json`](summary.json), and the [comparison report](../../../../benchmarks/3d-q1-q2-solver-path.md). These are state-solver parity and resource checks. Direct and matrix-free elasticity paths integrate identical clipped-face traction; these checks do not establish optimization convergence.
