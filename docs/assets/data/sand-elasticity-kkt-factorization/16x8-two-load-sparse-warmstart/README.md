# Elasticity SAND sparse KKT run · 16x8-two-load-sparse-warmstart

The production SQP uses the `sparse_umfpack` KKT backend when the base packed KKT dimension exceeds 1,000. This archive includes the case, optimizer trace, history, linear-solve trace, timing, resource record, and final density. See the factorization comparison report; sparse factorization does not remove the dense BFGS Hessian or dense KKT assembly.
