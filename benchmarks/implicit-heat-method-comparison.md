# Matched implicit heat method screen

NAND and SAND start from the same sampled ellipse, physical density mapping,
volume, conductivity interpolation, source and boundary conditions. Both
use a 0.25 area weighted filter and a 12-update budget. Independent conformal
P1 refinements evaluate each final physical field on the sampled polygon.

| Grid | Initial | NAND cut | SAND cut | Finest conformal NAND | Finest conformal SAND |
|---|---:|---:|---:|---:|---:|
| 17×15 | 5.28825 | 2.25924 | 5.09441 | 4.48589 | 5.93152 |
| 25×22 | 5.87207 | 3.21736 | 5.59864 | 4.08911 | 5.99083 |

Both methods stop at their update limits. SAND PDE residuals are below 9e−16,
but stationarity estimates are 2590 and 3.20. Independent initial states and
volumes match. The cut and conformal objectives differ substantially,
particularly on the coarse NAND mesh. The sampled polygon, boundary
enforcement and quadrature differ; these results do not establish operator
parity, mesh convergence or a ranking of converged methods. The separate
production SAND stop condition remains in force.

```sh
ulimit -v 4194304
python3 tools/cmake_build.py BUILD --target implicit_heat_method_comparison --parallel 1
BUILD/implicit_heat_method_comparison OUT
```

See the [histories and fields](../docs/assets/data/implicit-heat-method-comparison-20261216/).
