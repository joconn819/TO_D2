# 16×8 uniform filtered SAND · smallstep radius diagnostic

This experiment uses a physical density-filter radius of 0.1875 on the 2×1 cantilever. It ends with `stalled_step` after 806 updates, at compliance 7.141939 and projected stationarity 2.934e-03. The normalized Lagrangian-gradient component is 1.498e-11; normalized dual violation is 2.934e-03 with 94 active bounds. Per-load PDE residuals are ≤5.825e-15; independent NAND response gaps are ≤2.835e-14.

The smaller (0.05) packed step radius yields effectively the same objective, design, and dual-violation floor as the other step-size run. Wall time is 1:49.93; peak RSS is 83,116 KiB. This remains a tuning diagnostic and does not pass the stationarity gate or establish mesh convergence.
