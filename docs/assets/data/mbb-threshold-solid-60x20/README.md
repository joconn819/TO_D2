# Half-MBB thresholded-solid archive

The Q1 optimization produces one thresholded 606-cell mask and a watertight STL. Q1/Q2 direct solid analyses use this same binary geometry at three analysis resolutions. Each refinement level subdivides each retained design cell into a 2×2 block, preserving the exact outer boundary and supports/load corners.

| Analysis cells | Solid order | DOFs | Compliance | Relative free residual | Vertical force imbalance |
| --- | --- | ---: | ---: | ---: | ---: |
| 60×20 | Q1 | 1,614 | 198.8871542773 | 1.02e-12 | 5.53e-12 |
| 60×20 | Q2 | 5,664 | 210.2847785425 | 4.20e-12 | 1.28e-11 |
| 120×40 | Q1 | 5,664 | 206.9764835183 | 1.95e-12 | 8.97e-12 |
| 120×40 | Q2 | 21,036 | 214.3024435401 | 8.68e-12 | 9.34e-11 |
| 240×80 | Q1 | 21,036 | 211.9803205511 | 4.11e-12 | 2.41e-10 |
| 240×80 | Q2 | 80,868 | 217.3167071098 | 1.79e-11 | 4.16e-10 |

Successive compliance changes are 4.07% then 2.42% for Q1, and 1.91% then 1.41% for Q2. This ladder is not a convergence certificate and Q2 has no independent literature response. All six case runs use CPU Serial, SparseDirectUMFPACK, one thread, and the 8 GiB virtual-memory cap; level-2 runs peaked at 117 MiB (Q1) and 368 MiB (Q2).

[`metrics.json`](metrics.json) contains the machine-readable results. The runnable design/analysis-order cases are [`case.json`](case.json) for Q1 at 60×20, [`q1-design-q2-solid/case.json`](q1-design-q2-solid/case.json), [`q1-design-q1-refined-solid/case.json`](q1-design-q1-refined-solid/case.json), and [`q1-design-q2-refined-solid/case.json`](q1-design-q2-refined-solid/case.json), [`q1-design-q1-level2-solid/case.json`](q1-design-q1-level2-solid/case.json), and [`q1-design-q2-level2-solid/case.json`](q1-design-q2-level2-solid/case.json). The full level-2 summary is [`level2-summary.json`](level2-summary.json). See the [benchmark report](../../../../benchmarks/mbb-threshold-solid-60x20.md) for the protocol.
