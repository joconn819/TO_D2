# Adaptive selection on bounded local grids

## Coefficient weighting on the 2D heat fixture

An independent Q1 solve compares the pilot indicator with the energy of the
difference between the coarse solution and a uniformly refined solution.
The nested energy identity agrees with the compliance difference. On the
original frozen design, the unweighted ranking has Spearman correlation
−0.359 and its top quarter contains 9.62% of the energy difference.
The arithmetic coefficient weighting in `adaptive_weighted` gives 0.297
and 64.0%, respectively. The weighted policy divides the cell source term
by conductivity and weights each face jump by the inverse mean conductivity.
On its own final design, the corresponding fractions are 9.66% and 63.9%.
The native weighted selection matches the independent ranking. A six-update
case passes residual and volume gates and reproduces its history and design
after a checkpoint restart; a fixed-selection derivative check passes.

Five 8×8 heat designs give weighted correlations of 0.911–0.917 and top
quarter energy fractions of 56.7–59.8%. On the 3D heat fixture, weighting
raises correlation from 0.157 to 0.757, but the selected eighth captures
34.2% versus 37.2% for the original ranking. The 3D weighted run passes
restart and derivative checks. These are bounded comparisons; boundary
residuals and within-face variation are still omitted.
See the [case and indicator data](../docs/assets/data/local-heat-weighted-20261216/).
Reproduce the comparison with NumPy and SciPy:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 benchmarks/local_heat_indicator_check.py \
  --case cases/local-heat-adaptive-weighted.json \
  --design docs/assets/data/local-heat-weighted-20261216/local-heat-adaptive-weighted.design.csv \
  --executable build/repo-serial/verified-bin/topd2
```

## Traction indicator checks

Independent plane strain Q1 solves check the native traction ranking and
nested energy identity. On the 4×4 elastic fixture, Spearman correlation is
0.868 and the selected quarter captures 47.3% of the energy difference.
Five 8×8 designs give correlations of 0.704–0.735 and selected fractions
of 64.4–66.4%. The 3D elastic fixture gives 0.770 and 55.5% for the
selected eighth. These checks compare against one uniform refinement;
they do not establish an error bound. The
[elasticity archive](../docs/assets/data/local-elasticity-indicator-20261216/)
and [heat archive](../docs/assets/data/local-heat-weighted-20261216/)
contain the parent energies and rankings.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 benchmarks/local_indicator_3d_check.py \
  --case cases/local-elasticity-adaptive-3d.json \
  --design docs/assets/data/local-elasticity-adaptive-3d-20261216/local-elasticity-adaptive-3d.design.csv \
  --executable build/repo-serial/verified-bin/topd2
```

The `adaptive` policy solves the coarse Q1 problem, ranks parents, and splits
the highest ranked quarter in 2D or eighth in 3D. Heat uses cell source
residuals and jumps of mean normal conductivity flux. Elasticity uses jumps
of mean traction. Ties use row-major parent order. These indicators omit
boundary residuals and variation along each face.

The selected mesh is held fixed for differentiation. Changing the ranking
can switch the policy discontinuously; the gradient is the derivative on the
selected mesh. Design variables, passive roles, filter radius and volume
weights remain on the original grid. Histories record selected parent indices.

All four six-update cases pass residual and volume checks and reproduce
checkpoint replay byte for byte. On the frozen final designs:

| Case | Local compliance (DoFs) | Adaptive compliance (DoFs) | Uniform compliance (DoFs) |
|---|---:|---:|---:|
| Heat 2D | 2.72196 (41) | 2.58442 (41) | 2.80944 (81) |
| Heat 3D | 3.36279 (223) | 3.38861 (234) | 3.46704 (729) |
| Elasticity 2D | 371.27423 (82) | 375.75955 (84) | 418.61880 (162) |
| Elasticity 3D | 86.77754 (669) | 91.25758 (741) | 95.81101 (2187) |

The adaptive heat 2D response is farther from uniform than the fixed local
response. The other three are closer on these fixtures. This measures response
differences against one uniform rung; it does not establish estimator efficiency
or convergence. The C++ checks compare filtered derivatives with finite
differences where the selection remains fixed.

The `adaptive_hp` policy also promotes the children of the highest ranked
half of the selected parents to Q2. Its four case runs pass replay and
derivative checks. On their frozen final designs:

| Case | Adaptive hp compliance (DoFs) | Uniform Q1 compliance |
|---|---:|---:|
| Heat 2D | 2.58629 (71) | 2.80941 |
| Heat 3D | 3.40357 (578) | 3.46711 |
| Elasticity 2D | 379.61673 (148) | 418.24325 |
| Elasticity 3D | 91.71844 (1773) | 95.82656 |

These meshes are not nested with uniform Q1 because they contain Q2 cells.
Each update rebuilds the analysis mesh from the design grid and the new
ranking. Parents that leave the selected set return to Q1; promoted parents
can also return from Q2 to Q1. No design variables move between meshes.
The 3D heat histories each contain two parent coarsenings, and the hp history
also contains one demotion. The 3D elasticity histories each contain three
parent coarsenings. The 2D fixtures retain the same selected parents after
activation. The [transition audit](../docs/assets/data/local-adaptive-transitions-20261216/summary.json)
records the indices. Estimator validation remains open. The
corresponding `local-*-adaptive-hp*` archives contain histories and frozen
comparisons.

```sh
python3 benchmarks/local_adaptive_transitions.py --parent-count 32 \
  --history docs/assets/data/local-heat-adaptive-hp-3d-20261216/local-heat-adaptive-hp-3d.csv
```

Case histories and frozen comparisons are in
[heat 2D](../docs/assets/data/local-heat-adaptive-20261216/),
[heat 3D](../docs/assets/data/local-heat-adaptive-3d-20261216/),
[elasticity 2D](../docs/assets/data/local-elasticity-adaptive-20261216/), and
[elasticity 3D](../docs/assets/data/local-elasticity-adaptive-3d-20261216/).
For example:

```sh
ulimit -v 4194304
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 benchmarks/local_adaptive_study.py \
  --case cases/local-heat-adaptive.json \
  --design docs/assets/data/local-heat-adaptive-20261216/local-heat-adaptive.design.csv \
  --executable build/repo-serial/verified-bin/topd2
```
