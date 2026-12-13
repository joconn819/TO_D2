# Elasticity SAND sparse-row KKT run · 16×8 two-load · 1,000-update cap

This run uses direct cell-assembled sparse equality rows through the SQP active set and direct sparse `[H Aᵀ; A −δI]` UMFPACK assembly. It stops feasible and stationary at update 859. Both states are independently reanalyzed with deal.II/NAND. The BFGS Hessian remains dense and feasibility restoration still uses a dense state solve. See the matched report in `benchmarks/sand-elasticity-kkt-factorization.md` and Stage 6.B.3 in `docs/plan.html`.
