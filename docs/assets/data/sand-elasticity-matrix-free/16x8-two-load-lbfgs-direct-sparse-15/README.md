# 16×8 two-load L-BFGS with direct sparse KKT diagnostic

This 15-update uniform-start run isolates the limited-memory Hessian from GMRES: it uses 12-pair L-BFGS materialized for the direct sparse UMFPACK KKT solver. It stops at the update limit with compliance 14.3379854 and projected stationarity 690.24. PDE residual is 1.15e−14 and independent NAND compliance gap is below 1.1e−13. QP work took 2.80 s total; wall time was 3.03 s and peak RSS 129,600 KiB.

Stationarity remains poor with direct KKT solves, confirming that the current 12-pair L-BFGS model is not qualified for this case; this is not a GMRES-only issue. Full BFGS with sparse UMFPACK remains the verified production path.
