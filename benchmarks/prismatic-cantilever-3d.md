# Prismatic cantilever in 3D

This internal reference uses a 2×1×1 prism, x-min clamp, isotropic E=1
and ν=0.3, and vertical traction −1 on the centered 0.2×0.2 x-max patch.
The load integrates to −0.04 at every resolution. The physical filter
radius is 0.35, SIMP p=3, volume target 0.4, move limit 0.2 and change
tolerance 0.01 with a 100-update cap.

| Grid | Updates | Initial compliance | Final compliance | Stop |
|---|---:|---:|---:|---|
| 12×6×6 | 57 | 0.9501920 | 0.2385597 | change tolerance |
| 24×12×12 | 90 | 0.9847214 | 0.2448900 | change tolerance |

The independent Q1 assembly integrates clipped face tractions and matches
initial and final compliance within 2.39e−9 relative. Its maximum free
residual is 9.89e−11; force and moment imbalances are below 9.37e−13 and
5.32e−13. The fine response is 2.65% higher, so mesh independence is open.

The 24-grid threshold-0.5 solid preserves the clamp and load patches.
Attachments add 76 cells, giving 1,424 retained cells and volume 0.824074
(volume fraction 0.412037). Solid-only compliance is 0.1208324, maximum
displacement 3.07206, free residual 1.24e−11 and vertical force imbalance
5.52e−12. The realized solid uses full material and differs from the density
model. Response tolerance is 2e−6; solid residual and balance limits are 1e−8.

The [archive](../docs/assets/data/prismatic-cantilever-20261216/) contains
the fields, histories, independent references, resource traces and solid.
Run the two cases with `tools/topd2.py run`; use
`benchmarks/elasticity_3d_q1_reference.py` for each initial and final field.
The fine case also contains the realization settings for
`tools/topd2.py realize`.

## Third fixed-filter grid

The [48×24×24 run](../docs/assets/data/prismatic-mesh-ladder-20261224/ladder.json)
uses the same 0.35 physical filter, 0.2×0.2 load patch, material, volume target,
OC move limit and 0.01 change tolerance as the first two grids. It reached
the 100-update cap with maximum change 0.04676. Its compliance is 0.246721,
0.748% above the 24-grid value. The restricted-density mean absolute
difference is 0.00648 and the 0.5-threshold agreement is 99.884%.
The independent Q1 final response agrees within 3.76e−10 relative and the
load resultant remains −0.04. All linear residuals are below 1e−8.
The fine design has not reached the change tolerance, so these differences
do not establish optimized mesh convergence.

## Quasi-Newton optimized ladder

The fixed two-field OC path now supports a projected limited-memory
quasi-Newton proposal and Armijo search in 3D. The stopping gate checks
both design change and projected KKT stationarity. The independent Q1
checker reconstructs the physical filter from the exported raw design,
assembles the state and gradient, and fits the volume multiplier.

| Grid and start | Updates | Compliance | Projected stationarity | Stop |
| --- | ---: | ---: | ---: | --- |
| 12×6×6, uniform | 28 | 0.238384 | 0.000386 | Tolerance |
| 24×12×12, uniform | 41 | 0.244608 | 0.000119 | Tolerance |
| 48×24×24, uniform | 100 | 0.246538 | 0.015288 | Iteration limit |
| 48×24×24, prolonged 24-grid | 30 | 0.246444 | 0.0000131 | Tolerance |

The warm seed uses piecewise-constant prolongation of the raw design and
a bounded scalar shift to restore filtered volume. The warm fine result
has maximum change 0.00559. Independent objective differences are below
6e−14 and the reference free residuals are below 1e−10. Both 12 and 24
grids pass on Serial and CUDA. The two successive compliance changes
are 2.61% and 0.751%, using the warm fine result for the latter.
The restricted-density mean absolute differences are 0.02896 and
0.00640. This is evidence of decreasing differences across three
discrete designs. It does not certify continuum or global optimality.
The cold fine run missed the stationarity gate despite its small change.

[Run fields, histories and audits](../docs/assets/data/prismatic-quasi-newton-20261225/)
· [Warm comparison](../docs/assets/data/prismatic-quasi-newton-20261225/comparison-warm.json)

```sh
ulimit -v 4194304
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
PY=build/reference-venv/bin/python
$PY benchmarks/make_prismatic_warm_seed.py \
  --case cases/prismatic-cantilever-3d-48-quasi-newton.json \
  --coarse-design /tmp/prism24/prismatic-cantilever-3d-24-quasi-newton.design.csv \
  --output /tmp/prism-seed.json
$PY benchmarks/check_prismatic_quasi_newton.py /tmp/prism48 \
  --case cases/prismatic-cantilever-3d-48-quasi-newton-warm.json \
  --output /tmp/prism48-audit.json
```

```sh
ulimit -v 4194304
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 DEAL_II_NUM_THREADS=1
python3 tools/topd2.py run cases/prismatic-cantilever-3d-48.json \
  --executable build/repo-serial/projection-bin/topd2 --output-dir /tmp/prismatic-48 --no-realization
p=/tmp/prismatic-48/prismatic-cantilever-3d-48
python3 benchmarks/elasticity_3d_q1_reference.py cases/prismatic-cantilever-3d-48.json \
  --density-field "$p.vtu" --optimization-summary "$p.optimization.json" --phase final
python3 benchmarks/prismatic_mesh_ladder.py --fine-dir /tmp/prismatic-48 --output /tmp/ladder.json
```
