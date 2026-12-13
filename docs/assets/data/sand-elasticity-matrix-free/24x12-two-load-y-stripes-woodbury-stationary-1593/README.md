# 24×12 two-load y-striped matrix-free SAND · Woodbury stationary run

With the exact low-rank Woodbury Schur path, the y-striped start stops feasible and stationary after 1,593 updates, within the 1,800-update budget. Weighted compliance is 3.348989, volume is 0.4, and projected stationarity is 6.696e−7. Per-load PDE residuals are 6.689e−15 and 9.770e−15; independent NAND relative compliance gaps are 1.572e−13 and 8.476e−14.

The run performs 5,296 QP solves and 10,826 GMRES iterations, reaches maximum KKT dimension 3,152, and has maximum true KKT residual 9.492e−8. Wall time is 5:38.13; peak RSS is 404,460 KiB; QP solve time is 327.45 s. This is the third stationary 24×12 start with the Woodbury route. The uniform, x-striped, and y-striped starts reach distinct objectives (3.544433, 3.389446, and 3.348989), so start sensitivity remains visible. Peak memory depends on trajectory, and mesh convergence remains open.

Reproduce from the repository root with `python3 tools/topd2.py run docs/assets/data/sand-elasticity-matrix-free/24x12-two-load-y-stripes-woodbury-stationary-1593/case.json --executable build/repo-serial/topd2 --output-dir /tmp/topd2-sand-24x12-woodbury-ystripes --no-realization --gnu-time /usr/bin/time --gnu-time-log /tmp/topd2-sand-24x12-woodbury-ystripes/resource.txt`.
