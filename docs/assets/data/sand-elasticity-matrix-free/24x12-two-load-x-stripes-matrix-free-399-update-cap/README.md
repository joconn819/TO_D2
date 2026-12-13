# 24×12 two-load x-striped matrix-free SAND · 399-update run

The original x-striped design accepts 399 updates and stops at the 400-iteration limit. Weighted compliance falls from 23.6711 to 3.56394; volume remains 0.4 and projected stationarity is 1.5708e−2, above the 1e−6 target. Per-load PDE residuals are 5.76e−15 and 6.61e−15; independent NAND compliance gaps are 1.22e−13 and 1.99e−13 relative.

The run uses 12-pair dynamically scaled L-BFGS, matrix-free restarted GMRES, and the exact sparse inverse-Hessian Schur factor. It performs 997 QP solves and 1,994 GMRES iterations. Wall time is 16:35.60 and peak RSS is 388,004 KiB. This is feasible objective progress, not a stationarity or mesh-convergence result.

Reproduce from the repository root with `python3 tools/topd2.py run docs/assets/data/sand-elasticity-matrix-free/24x12-two-load-x-stripes-matrix-free-399-update-cap/case.json --executable build/repo-serial/topd2 --output-dir /tmp/topd2-sand-24x12-400 --no-realization --gnu-time /usr/bin/time --gnu-time-log /tmp/topd2-sand-24x12-400/resource.txt`.
