# 16×8 two-load matrix-free SQP with dynamically scaled L-BFGS

The uniform-start 16×8 case stops feasible and stationary after 365 updates with compliance 3.512735978 and projected stationarity 7.07565e−7. Per-load PDE residuals are 5.78e−15 and 5.12e−15; independent NAND compliance gaps are 1.18e−14 for both loads. The run uses 12-pair limited-memory BFGS with dynamic direct scale `γ = yᵀy/(sᵀy)`, restarted matrix-free GMRES, and an exact inverse-Hessian Schur matrix factored by sparse UMFPACK. It records 1,634 GMRES iterations, 3,268 KKT matvecs, one maximum restart, no recovered linear failures, and a maximum true KKT residual of 8.22e−9. No Hessian reset was needed. Wall time was 2:25.97 and peak RSS was 139,016 KiB.

A matched direct sparse UMFPACK KKT run with the same dynamically scaled L-BFGS model stops at update 467, with compliance 3.512736019, stationarity 6.81e−7, 2:49.36 wall time, and 143,528 KiB peak RSS. The matrix-free run reaches essentially the same stationary point about 14% sooner and with about 3% less peak RSS. The earlier full-BFGS sparse-state-restoration run stops at update 785 with compliance 3.419329 and stationarity 7.538e−7. This is a different stationary point about 2.7% higher in compliance; no trajectory or objective parity is claimed. Mesh convergence and multi-start robustness remain open.

Reproduce from the repository root with the configured large-tier L-BFGS/matrix-free path:

```sh
python3 tools/topd2.py run case.json --executable build/repo-serial/topd2 \
  --output-dir /tmp/topd2-lbfgs-dynamic-scale-matrix-free-365 \
  --no-realization --gnu-time /usr/bin/time \
  --gnu-time-log /tmp/topd2-lbfgs-dynamic-scale-matrix-free-365.time
```
