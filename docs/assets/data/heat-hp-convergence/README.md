# Fixed-density square heat Q1/Q2 ladder

This is the 2D `uniform_square_center_sink` adaptation: unit uniform source, centered 5%-width isothermal sink, insulated remaining boundary, thermal compliance, and a full-density uniform field. It is an adaptation, not a Dirker–Meyer reproduction. Q1 and Q2 runs use assembled SparseDirectUMFPACK on CPU Serial with zero optimization updates. Three pairs have equal analysis DoFs (1,681; 6,561; 25,921).

The finest peak RSS is 112.3 MiB. Recomputed constrained-system residuals are at most 1.73e-11. The coarse Q2 20×20 response is strongly pre-asymptotic; the two finer equal-DoF pairs differ by 1.01% and 0.51%. These are PDE response checks, not optimized or realized topology results. Each subfolder archives its case, resolved settings, manifest, history, true-residual trace, timing, and GNU time report.

See [`benchmarks/heat-hp-convergence.md`](../../../../benchmarks/heat-hp-convergence.md) for the data and interpretation.
