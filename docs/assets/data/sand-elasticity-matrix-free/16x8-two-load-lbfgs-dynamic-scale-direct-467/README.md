# 16×8 two-load dynamically scaled L-BFGS with sparse KKT

The uniform-start 16×8 case stops feasible and stationary after 467 updates with compliance 3.5127360 and projected stationarity 6.81e−7. Both PDE residuals are below 8.81e−15, and independent per-load NAND compliance gaps are 5.66e−14 and 4.33e−14. Peak RSS is 143,528 KiB and wall time is 2:49.36. No Hessian resets were needed; the largest conservative L-BFGS entry bound was 231,588.

This experiment enabled a 12-pair L-BFGS Hessian with standard dynamic direct scaling `γ = yᵀy/(sᵀy)` and used direct sparse UMFPACK KKT solves. It is a different stationary point from the verified full-BFGS update-785 path (compliance 3.419329); it establishes a first converged limited-memory result on this tier, not trajectory parity or mesh convergence.

The case and raw outputs are saved here. To reproduce from the current repository, enable `sqp.lbfgs_memory = 12` in the large-elasticity branch in `Models/ElasticitySANDOptimization.cc`, keep `sqp.use_matrix_free_kkt` false, and keep `sqp.sparse_kkt_linear_solver` set to `optimizers::sparse_umfpack_sparse_kkt_solve`; then build serially and run `case.json`.
