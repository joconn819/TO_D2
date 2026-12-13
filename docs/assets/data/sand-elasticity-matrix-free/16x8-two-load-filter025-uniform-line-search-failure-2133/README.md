# 16×8 two-load uniform start · filtered SAND line-search diagnostic

This experimental fixed-radius run used density filtering with physical radius 0.25 on a 2×1 domain. It ended with `line_search_failed` after 2,133 updates at weighted compliance 8.508231, projected stationarity 9.078e-04, and volume 0.400. Per-load PDE residuals are at most 2.952e-15; independent NAND response gaps are at most 5.281e-14. The maximum relative KKT residual is 5.693e-08; the maximum KKT dimension is 1,446.

It ran for 7:46.38 and peaked at 83,272 KiB RSS under the 4 GiB cap. The topology, case, initial field when supplied, solver trace, and resource record are retained here. The run does not pass the stationarity gate and is not mesh-convergence evidence.
