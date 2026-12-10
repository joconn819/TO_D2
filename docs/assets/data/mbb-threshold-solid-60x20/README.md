# Half-MBB thresholded-solid archive

The Q1 optimization produces one thresholded 606-cell mask and a watertight STL. The `full-run/` directory contains its Q1 solid reanalysis. The `q1-design-q2-solid/` directory contains a repeated Q1 optimization and the Q2 solid reanalysis; the output mask was compared cell-for-cell with the Q1 solid run and is identical. Only the solid-analysis polynomial order changes.

| Solid order | DOFs | Compliance | Relative free residual | Vertical force imbalance |
| --- | ---: | ---: | ---: | ---: |
| Q1 | 1,614 | 198.8871542773 | 1.02e-12 | 5.53e-12 |
| Q2 | 5,664 | 210.2847785425 | 4.20e-12 | 1.28e-11 |

These are finite-mesh response checks for one realized mask. They do not establish mesh convergence or independently validate the Q2 optimization. See [`metrics.json`](metrics.json) for machine-readable values and [`../../../../benchmarks/mbb-threshold-solid-60x20.md`](../../../../benchmarks/mbb-threshold-solid-60x20.md) for the protocol.
