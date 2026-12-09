# Independent 80×80 center-sink heat references

This archive supports [`benchmarks/heat-uniform-square-center-sink-reference-results.md`](../../../../benchmarks/heat-uniform-square-center-sink-reference-results.md).

- `initial-independent-reference.json` and `initial-temperature.npy`: independent Q1/SciPy solve at uniform physical density 0.1.
- `application-direct/`: checked-in fixed-density case, assembled SparseDirectUMFPACK outputs, run manifest, residual trace, and timing/memory record.
- `optimized-density-source.vtu`: final VTU from the archived 20-update 80×80 case; `optimized-density.npy` is its cell-center mapped `[y,x]` Float64 array.
- `optimized-independent-reference.json` and `optimized-temperature.npy`: independent solution for that saved final field.
- `optimized-source-*`: the input settings, history, and response record used to identify the optimized field.

The separate reference has free residuals below `6e-14` and heat-balance errors below `1.3e-13`. Initial and optimized response comparisons are in the report. The optimized design stopped at a fixed 20-update cap; this archive is not convergence evidence or a literature reproduction.
