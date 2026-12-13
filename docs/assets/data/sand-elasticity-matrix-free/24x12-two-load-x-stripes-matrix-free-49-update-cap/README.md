# 24×12 two-load x-striped matrix-free SAND · 49-update diagnostic

A 50-iteration-budget run accepts 49 updates and stops at the iteration limit. Weighted compliance falls from 23.6711 to 10.2517; volume remains 0.4 and projected stationarity is 0.4572, above the 1e−6 target. Per-load PDE residuals are 9.28e−15 and 1.36e−14. Independent per-load NAND compliance gaps are 6.79e−14 and 1.79e−13 relative.

The run uses 12-pair dynamically scaled L-BFGS, matrix-free restarted GMRES, and the exact sparse inverse-Hessian Schur factor. It performs 76 QP solves and 152 GMRES iterations; the maximum recorded KKT dimension is 2,893 including active bounds. Wall time is 1:07.70 and peak RSS is 308,696 KiB. It demonstrates early progress and bounded resource use, not optimizer convergence or mesh qualification.

Reproduce from the repository root with:

```sh
python3 tools/topd2.py run docs/assets/data/sand-elasticity-matrix-free/24x12-two-load-x-stripes-matrix-free-49-update-cap/case.json \
  --executable build/repo-serial/topd2 \
  --output-dir /tmp/topd2-sand-24x12-xstripe-50iter \
  --no-realization --gnu-time /usr/bin/time \
  --gnu-time-log /tmp/topd2-sand-24x12-xstripe-50iter/resource.txt
```
