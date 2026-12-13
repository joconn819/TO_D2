# 24×12 two-load x-striped matrix-free SAND · stationary run

The original x-striped start stopped after 918 accepted updates with `feasible_and_stationary` under the 1,200-update budget. Weighted compliance fell from 23.671113 to 3.337842; volume remained 0.4 and projected stationarity reached 6.335e−7 (the gate is 1e−6). The two per-load PDE residuals are 8.528e−15 and 6.611e−15. Independent NAND reanalysis relative compliance gaps are 2.55e−14 and 1.53e−14.

The run uses 12-pair dynamically scaled L-BFGS, matrix-free restarted GMRES, and the exact sparse inverse-Hessian Schur factor. It performs 2,659 QP solves and 5,321 GMRES iterations; maximum KKT dimension is 3,155, maximum true linear residual 9.37e−8. Wall time is 48:27.82 and peak RSS is 408,520 KiB. This establishes one stationary refined-mesh result. It does not establish mesh convergence or multi-start robustness.

Reproduce from the repository root with `python3 tools/topd2.py run docs/assets/data/sand-elasticity-matrix-free/24x12-two-load-x-stripes-matrix-free-stationary-918/case.json --executable build/repo-serial/topd2 --output-dir /tmp/topd2-sand-24x12-stationary --no-realization --gnu-time /usr/bin/time --gnu-time-log /tmp/topd2-sand-24x12-stationary/resource.txt`.
