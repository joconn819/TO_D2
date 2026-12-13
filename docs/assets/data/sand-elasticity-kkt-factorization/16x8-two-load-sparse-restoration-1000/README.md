# Elasticity SAND sparse-row restoration run · 16×8 two-load

This run uses sparse cell-assembled equality rows in the SQP, sparse UMFPACK KKT assembly, and a sparse UMFPACK state solve for initial equilibrium and feasibility restoration. The state factorization is reused across the two load RHS at each density. The uniform-start case stops feasible and stationary at update 785. Both loads are independently reanalyzed with NAND. A 4 GiB address-space cap was applied. The full BFGS Hessian remains dense. See `benchmarks/sand-elasticity-kkt-factorization.md` and Stage 6.B.3 in `docs/plan.html`.
