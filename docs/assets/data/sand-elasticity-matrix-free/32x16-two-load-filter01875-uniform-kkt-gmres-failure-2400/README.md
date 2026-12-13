# 32×16 two-load elasticity SAND · physical filter KKT GMRES failure

This run attempted the uniform-start fine rung matching the stationary 16×8
case, using the same physical filter radius 0.1875 on the 2×1 domain. The
radius is 1.5 cell spacings on the coarse grid and 3 spacings on this grid.

The optimizer exited with a dense SQP KKT system failure after regularization
retries. Matrix-free KKT GMRES reached its 10,000-iteration limit with relative
residual 1.02e−4. The run was configured for at most 2,400 optimization
updates, but no optimization summary or checkpoint was written, so the exact
update count, objective, stationarity, per-load PDE residuals, and design
quality are unavailable. This is a linear-solver diagnostic, not an optimized
design or mesh-convergence result.

Wall time was 2:29:20 and maximum resident memory was 931,264 KiB. The case,
resolved input, resource log, and terminal error are preserved here. No final
density or optimization diagnostics were produced.
