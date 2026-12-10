# Half-MBB thresholded-solid archive

The Q1 optimization produces one thresholded 606-cell mask and a watertight STL. Q1/Q2 direct solid analyses use this same binary geometry at two analysis resolutions. Refinement level 1 subdivides each retained design cell into a 2×2 block, preserving the exact outer boundary and supports/load corners.

| Analysis cells | Solid order | DOFs | Compliance | Relative free residual | Vertical force imbalance |
| --- | --- | ---: | ---: | ---: | ---: |
| 60×20 | Q1 | 1,614 | 198.8871542773 | 1.02e-12 | 5.53e-12 |
| 60×20 | Q2 | 5,664 | 210.2847785425 | 4.20e-12 | 1.28e-11 |
| 120×40 | Q1 | 5,664 | 206.9764835183 | 1.95e-12 | 8.97e-12 |
| 120×40 | Q2 | 21,036 | 214.3024435401 | 8.68e-12 | 9.34e-11 |

From level 0 to level 1, compliance changes by 4.07% for Q1 and 1.91% for Q2. This single refinement is not a convergence certificate and Q2 has no independent literature response. All four case runs use CPU Serial, SparseDirectUMFPACK, one thread, and the 8 GiB virtual-memory cap; the refined runs peaked below 70 MiB RSS.

[`metrics.json`](metrics.json) contains the machine-readable results. The runnable design/analysis-order cases are [`case.json`](case.json) for Q1 at 60×20, [`q1-design-q2-solid/case.json`](q1-design-q2-solid/case.json), [`q1-design-q1-refined-solid/case.json`](q1-design-q1-refined-solid/case.json), and [`q1-design-q2-refined-solid/case.json`](q1-design-q2-refined-solid/case.json). See the [benchmark report](../../../../benchmarks/mbb-threshold-solid-60x20.md) for the protocol.
