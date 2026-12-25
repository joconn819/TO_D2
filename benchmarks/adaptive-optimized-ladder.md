# Optimized adaptive design ladder

This bounded 2D study compares the native centered-patch selector with
uniform Q1 analysis on three design grids for heat and plane-strain elasticity.
The physical filter radius is 0.38, the volume target is 0.4, and each run
uses 20 updates with move limit 0.05. All cells are design cells. Heat uses
a unit source and left sink. Elasticity uses a left clamp and unit downward
right-edge traction on a 2 by 1 rectangle.

Each final design is reanalyzed on the same twice-refined uniform Q1 grid
for its design resolution. A separate SciPy assembly checks that response.
The projected change below is one update evaluated with the uniform gradient
at the final design. It is a diagnostic of the update map, not a KKT norm.

| Physics | Design grid | Adaptive uniform reanalysis | Uniform-optimized reanalysis | Adaptive projected change |
|---|---|---:|---:|---:|
| Heat | 4×4 | 3.273174 | 3.272383 | 0.00224 |
| Heat | 8×8 | 3.156054 | 3.155662 | 0.00603 |
| Heat | 16×16 | 3.125399 | 3.125293 | 0.00797 |
| Elasticity | 8×4 | 316.811450 | 316.703371 | 0.01686 |
| Elasticity | 16×8 | 301.637846 | 301.618105 | 0.02392 |
| Elasticity | 32×16 | 300.062128 | 300.042963 | 0.02396 |

The largest independent uniform-response relative gap is approximately
1e-12. The adaptive analysis uses fewer DoFs than uniform analysis.
Responses approach one another on these grids, but the 20-update runs do
not establish stationarity or mesh convergence. The selector may change
between updates. The study covers 2D and does not establish a continuum bound.

[Designs and results](../docs/assets/data/adaptive-optimized-ladder-20261224/summary.json)

```sh
ulimit -v 4194304
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 build/reference-venv/bin/python \
  benchmarks/adaptive_optimized_ladder.py \
  --executable build/repo-serial/projection-bin/topd2 --output /tmp/adaptive-optimized.json
```
