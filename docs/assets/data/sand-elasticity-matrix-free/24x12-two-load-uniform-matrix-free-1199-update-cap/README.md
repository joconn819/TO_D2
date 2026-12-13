# 24×12 two-load uniform-start matrix-free SAND · 1,199-update run

The uniform 0.4-density start accepts 1,199 updates and stops at the 1,200-iteration limit. Weighted compliance falls from 22.155384 to 3.567802; volume remains 0.4, but projected stationarity is 5.025e−2, well above 1e−6. Per-load PDE residuals are 5.263e−15 and 1.110e−14. Independent NAND relative compliance gaps are 6.46e−14 and 3.44e−14.

This run uses 12-pair dynamically scaled L-BFGS and matrix-free restarted GMRES with the exact sparse inverse-Hessian Schur factor. It performs 3,409 QP solves and 6,818 GMRES iterations, with maximum KKT dimension 3,129 and maximum true linear residual 2.514e−8. Wall time is 1:03:16 and peak RSS is 398,296 KiB. Compared with the x-striped 24×12 start, this uniform start reaches a different, nonstationary endpoint with higher compliance. It demonstrates start sensitivity; it is not a stationary or mesh-convergence result.

Reproduce from the repository root with `python3 tools/topd2.py run docs/assets/data/sand-elasticity-matrix-free/24x12-two-load-uniform-matrix-free-1199-update-cap/case.json --executable build/repo-serial/topd2 --output-dir /tmp/topd2-sand-24x12-uniform --no-realization --gnu-time /usr/bin/time --gnu-time-log /tmp/topd2-sand-24x12-uniform/resource.txt`.
