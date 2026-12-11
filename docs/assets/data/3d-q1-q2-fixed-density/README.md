# 3D fixed-density ladder archive

Eight sequential CPU Serial `SparseDirectUMFPACK` cases. Each directory contains the case input, resolved configuration, optimization summary, history CSV, linear solve residual trace, timing JSON, and GNU time resource report. No density visualization or STL is included because these are uniform fixed-density solver references, not topology solves. The elasticity cases use exact clipped-face integration for the same 0.25×0.25 physical patch on every mesh, with resultant force −0.0625.

See [`summary.csv`](summary.csv), [`summary.json`](summary.json), and the [full interpretation and caveats](../../../../benchmarks/3d-q1-q2-fixed-density.md). A larger equal-DoF cantilever check at 16×16×32 / 8×8×16 is archived [separately](../3d-cantilever-16x16x32-q1-q2/).
