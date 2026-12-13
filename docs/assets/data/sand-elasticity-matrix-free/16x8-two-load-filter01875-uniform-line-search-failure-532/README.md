# 16×8 uniform filtered SAND · largerstep radius diagnostic

This experiment uses a physical density-filter radius of 0.1875 on the 2×1 cantilever. It ends with `line_search_failed` after 532 updates, at compliance 7.141939 and projected stationarity 2.934e-03. The normalized Lagrangian-gradient component is 1.463e-10; normalized dual violation is 2.934e-03 with 94 active bounds. Per-load PDE residuals are ≤4.691e-15; independent NAND response gaps are ≤7.909e-14.

The larger (0.25) packed step radius yields effectively the same objective, design, and dual-violation floor as the other step-size run. Wall time is 1:22.64; peak RSS is 83,844 KiB. This remains a tuning diagnostic and does not pass the stationarity gate or establish mesh convergence.
