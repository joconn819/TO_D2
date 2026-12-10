# Connected BESO 512×256 archive

This archive stores a matched 35-update CPU Serial BESO_CONNECTED cantilever run. The case input and resolved settings are included, alongside the history CSV, binary density VTU, linear-solve true-residual trace, timing report, topology metrics, and density preview.

- Target volume: 0.4; final discrete volume: 0.399993896484375 (52,428 of 131,072 cells).
- Filter: density-weighted one-field sensitivity, radius 0.01875 (4.8 cell widths), on-the-fly storage.
- Load: vertical traction on the centered 20% of the free end.
- Solver: CPU Serial CGSSOR, relative tolerance 5e-9, maximum 6,000 iterations.
- Compliance: 1.453738831780091 initially, 2.7721107504694324 after update 35.
- Topology: one four-neighbor component, no components of 10 cells or fewer; all clamp and centered-load cells retained.
- Resource use: 732.84 seconds wall time, 250,908 KiB peak RSS.
- Maximum recomputed true residual: 5.0007994656249225e-9.

The comparison and interpretation are in [`benchmarks/beso-connected-512x256.md`](../../../../benchmarks/beso-connected-512x256.md). The large connected run is fixed-budget evidence and does not establish convergence.
