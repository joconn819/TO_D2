# 16×8 two-load x-striped matrix-free SQP

A distinct x-striped density start reaches feasible-and-stationary status with the production 12-pair dynamically scaled L-BFGS/matrix-free GMRES/exact-Schur path after 380 updates. Compliance is 3.417822551 and projected stationarity 6.79853e−7. Per-load PDE residuals are 3.31e−15 and 4.09e−15; independent NAND compliance gaps are 4.39e−14 and 1.59e−14. The run records 1,658 GMRES iterations, 3,316 KKT matvecs, and maximum true relative KKT residual 3.37e−9 against tolerance 1e−7. Wall time is 2:31.90 and peak RSS is 141,772 KiB.

The uniform-start matrix-free run also converges (update 365, compliance 3.512736). The x-striped start finds a different point with about 2.7% lower compliance, close to the prior full-BFGS sparse-restoration point (3.419329). Two starts therefore pass the stationarity and independent-reanalysis checks, but their objective difference shows initialization sensitivity rather than a unique solution; more starts and mesh-level qualification remain open.

The structured initial field is in `initial-design.json`; its values are x-periodic with mean density 0.4. Reproduce from the repository root with the current large-tier configuration:

```sh
python3 tools/topd2.py run case.json --executable build/repo-serial/topd2 \
  --output-dir /tmp/topd2-lbfgs-xstripe \
  --no-realization --gnu-time /usr/bin/time \
  --gnu-time-log /tmp/topd2-lbfgs-xstripe/resource.txt
```
