# Elasticity SAND sparse-row KKT run · 16×8 two-load · 100-update cap

This run uses the direct cell-assembled sparse equality Jacobian through the SQP active-set path and direct sparse [H Aᵀ; A −δI] UMFPACK assembly. It matches the archived sparse-KKT 100-update trace exactly at the recorded objective and stationarity. The full BFGS Hessian remains dense, and feasibility restoration still uses a dense state solve. The run ends at its fixed update cap and does not establish optimizer convergence.

See the sparse-row and KKT comparison in `benchmarks/sand-elasticity-kkt-factorization.md` and Stage 6.B.3 in `docs/plan.html`.
