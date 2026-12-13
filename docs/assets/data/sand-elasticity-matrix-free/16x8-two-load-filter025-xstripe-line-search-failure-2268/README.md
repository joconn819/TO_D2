# 16×8 two-load xstripe start · filtered SAND line-search diagnostic

This experimental fixed-radius run used density filtering with physical radius 0.25 on a 2×1 domain. It ended with `line_search_failed` after 2,268 updates at weighted compliance 8.457667, projected stationarity 2.549e-03, and volume 0.400. Per-load PDE residuals are at most 3.862e-15; independent NAND response gaps are at most 4.476e-14. The maximum relative KKT residual is 7.568e-08; the maximum KKT dimension is 1,452.

It ran for 7:10.05 and peaked at 125,304 KiB RSS under the 4 GiB cap. The topology, case, initial field when supplied, solver trace, and resource record are retained here. The run does not pass the stationarity gate and is not mesh-convergence evidence.
