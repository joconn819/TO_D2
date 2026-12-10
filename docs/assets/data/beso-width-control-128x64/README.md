# BESO maximum-width ranking screen artifacts

This folder contains the comparison figure, selected binary fields, optimization histories and summaries, realized-solid records, and independent solid-reanalysis responses for the 128×64 width-control screen.

| Penalty weight | Main files |
|---:|---|
| 0.0001 | [`density`](beso-width-control-128x64-12cells-0001-density.vtu) · [`history`](beso-width-control-128x64-12cells-0001-history.csv) · [`optimization`](beso-width-control-128x64-12cells-0001-optimization.json) · [`realization`](beso-width-control-128x64-12cells-0001-realization.json) · [`solid response`](beso-width-control-128x64-12cells-0001-reanalysis.json) |
| 0.0002 CPU | [`density`](beso-width-control-128x64-12cells-0002-density.vtu) · [`history`](beso-width-control-128x64-12cells-0002-history.csv) · [`optimization`](beso-width-control-128x64-12cells-0002-optimization.json) · [`realization`](beso-width-control-128x64-12cells-0002-realization.json) · [`solid response`](beso-width-control-128x64-12cells-0002-reanalysis.json) |
| 0.0002 CUDA | [density field](beso-width-control-128x64-12cells-0002-cuda.vtu), binary cell values identical to the CPU run |
| 0.0004 CPU | [`density`](beso-width-control-128x64-12cells-0004-density.vtu) · [`history`](beso-width-control-128x64-12cells-0004-history.csv) · [`optimization`](beso-width-control-128x64-12cells-0004-optimization.json) · [`realization`](beso-width-control-128x64-12cells-0004-realization.json) · [`solid response`](beso-width-control-128x64-12cells-0004-reanalysis.json) |
| 0.0004 CUDA | [density field](beso-width-control-128x64-12cells-0004-cuda-density.vtu), binary cell values identical to the CPU run |
| 0.001 | [`density`](beso-width-control-128x64-12cells-001-density.vtu) · [`history`](beso-width-control-128x64-12cells-001-history.csv) · [`optimization`](beso-width-control-128x64-12cells-001-optimization.json) · [`realization`](beso-width-control-128x64-12cells-001-realization.json) · [`solid response`](beso-width-control-128x64-12cells-001-reanalysis.json) |

The reference density and its selected solid are in [`beso-cycle-detection-128x64`](../beso-cycle-detection-128x64/README.md). See the [screen report](../../../../benchmarks/beso-maximum-width-screen.md) for the measured width/response tradeoff and limitations.
