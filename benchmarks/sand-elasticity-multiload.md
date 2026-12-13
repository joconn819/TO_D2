# Elasticity SAND weighted multi-load support

The bounded 2D Q1 plane-strain elasticity SAND_SQP path now accepts named load
cases for a volume-only compliance objective. All load cases share one density
field and have independent full-space displacement states and PDE equality
blocks. The objective is the normalized weighted sum
`sum(weight_i * f_i^T u_i)`; weights must be positive and sum to one. The
8×4 runnable configuration is
[`cases/sand-sqp-elasticity-two-load-2d-8x4.json`](../cases/sand-sqp-elasticity-two-load-2d-8x4.json).

The optimizer now checks the combined variable count before dense subproblem
allocation (maximum 768 variables), while retaining the existing maximum of
32 design cells and 128 state DoFs per load. The final design is independently
re-analyzed with the NAND solver for each load. The optimization summary
records each load's initial and final SAND/NAND compliance, relative response
gap, and SAND PDE residual, and identifies the aggregate as `weighted_sum`.
KS stress aggregation remains single-load because a
multi-load stress response has not been defined.

This is implementation coverage only: the new two-load configuration has not
yet been run, and no compliance, residual, stationarity, or runtime numbers are
claimed. The required next evidence is a run with per-state PDE residuals and
weighted-compliance agreement against the independent NAND re-analyses. The
separate single-load stress pilot remains the latest large SAND run; its
2,000-update feasibility and 3.52e−3 stationarity are recorded in
[`sand-elasticity-ks-stress-constraint.md`](sand-elasticity-ks-stress-constraint.md).
