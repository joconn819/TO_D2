# Bounded SAND heat response-constraint integration

This 8×4 Q1 CPU Serial case checks a named-region mean-temperature upper bound alongside the volume inequality. It reached response feasibility at update 599 of the 600-update budget. The optimizer stopped at `iteration_limit` with projected stationarity 3.43e-5; treat this as feasible integration evidence, not a converged optimization result.

- Case: `cases/sand-sqp-heat-mean-temperature-constraint-2d.json`
- Metrics: `metrics.json`
- Iteration history: `history.csv`
- Checks: PDE residual 4.44e-16, independent NAND state gap 5.77e-15, volume fraction 0.400000, normalized mean-temperature constraint residual −0.703590.
