# 24×12 two-load x-striped matrix-free SAND · 599-update run

The original x-striped start accepts 599 updates and stops at the 600-iteration limit. Weighted compliance falls from 23.6711 to 3.36752; volume remains 0.4 and projected stationarity is 4.8203e−3, above the 1e−6 target. Per-load PDE residuals are 9.87e−15 and 1.04e−14. Independent NAND compliance gaps are 3.85e−13 and 2.45e−13 relative.

The run uses 12-pair dynamically scaled L-BFGS, matrix-free restarted GMRES, and the exact sparse inverse-Hessian Schur factor. It performs 1,527 QP solves and 3,057 GMRES iterations, with maximum KKT dimension 3,142 including active bounds. Wall time is 26:19.33 and peak RSS is 402,988 KiB. It improves the feasible design but remains above the stationarity gate; this is not a mesh-convergence result.

Reproduce from the repository root with `python3 tools/topd2.py run docs/assets/data/sand-elasticity-matrix-free/24x12-two-load-x-stripes-matrix-free-599-update-cap/case.json --executable build/repo-serial/topd2 --output-dir /tmp/topd2-sand-24x12-600 --no-realization --gnu-time /usr/bin/time --gnu-time-log /tmp/topd2-sand-24x12-600/resource.txt`.
