# 16×8 two-load y-striped matrix-free SQP

A distinct y-striped density start reaches feasible-and-stationary status with the production 12-pair dynamically scaled L-BFGS/matrix-free GMRES/exact-Schur path after 439 updates. Compliance is 3.420147718 and projected stationarity 6.66961e−7. Per-load PDE residuals are 6.88e−15 and 9.83e−15; independent NAND compliance gaps are 3.72e−14 and 7.46e−14. The run records 2,420 GMRES iterations, 4,840 KKT matvecs, and maximum true relative KKT residual 3.79e−9 against tolerance 1e−7. Wall time is 3:41.20 and peak RSS is 142,760 KiB.

Uniform, x-striped, and y-striped starts all pass stationarity. Their final compliance ranges from 3.417823 to 3.512736, so initialization selects among distinct stationary points; the y-striped point is within 0.03% of the earlier full-BFGS sparse-restoration result. This is a three-start screen on one mesh, not proof of broad initialization robustness or mesh convergence.

The structured initial field is in `initial-design.json`; its values vary periodically by row and have mean density 0.4. Reproduce from the repository root with the current large-tier configuration:

```sh
python3 tools/topd2.py run case.json --executable build/repo-serial/topd2 \
  --output-dir /tmp/topd2-lbfgs-ystripe \
  --no-realization --gnu-time /usr/bin/time \
  --gnu-time-log /tmp/topd2-lbfgs-ystripe/resource.txt
```
