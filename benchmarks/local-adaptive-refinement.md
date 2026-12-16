# Adaptive selection on bounded local grids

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
