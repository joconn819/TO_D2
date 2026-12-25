# Adaptive selection and constrained optimization

The native local-transfer evaluators accept a `fixed_patch` policy with
explicit `fixed_parents`. Parent indices use x-first row-major order.
This holds the selected Q1 analysis mesh fixed as the design changes.
The native adaptive selector can supply the indices. Empty, duplicate and
out-of-range selections are rejected.

Serial and CUDA CTest checks cover heat and elasticity in 2D and 3D.
They compare frozen and adaptive responses at the selection design,
check the frozen gradient with central differences, and exercise invalid
selections. These PDE solves run on the CPU in both builds.

## Descent and stationarity experiments

The [descent reference](../benchmarks/adaptive_descent_reference.py) tests
a backtracking update on each physics and dimension. The adaptive selector
can change the objective discontinuously. The frozen variant evaluates
trial steps on the current mesh and accepts a newly selected mesh only
when its objective does not increase. It therefore optimizes a sequence
of fixed discrete problems.

| Fixture | Reselect each trial | Freeze and guard reselection |
|---|---|---|
| Heat 2D | 60 updates, cap | 60 updates, cap |
| Elasticity 2D | 60 updates, cap | 60 updates, cap |
| Heat 3D | Line search limit at 44 | 60 updates, cap |
| Elasticity 3D | 60 updates, cap | 60 updates, cap |

The [SLSQP study](../benchmarks/adaptive_sqp_reference.py) optimizes
frozen meshes with an explicit volume inequality and analytic gradients.
Three fixtures reach the 80-iteration limit. The 3D elasticity fixture
meets the solver stop and has a projected residual of 2.05e−5 on its frozen
mesh. Reselection would increase its objective, so the mesh is retained.
The [projected L-BFGS-B study](../benchmarks/adaptive_projected_lbfgs.py)
checks the projection chain rule and enforces volume by projection.
All four fixtures reach the function evaluation limit with projected
residuals above 1e−3.

The residual is the infinity norm of a unit projected gradient step,
with objective scaled by initial compliance. It measures stationarity
on the frozen mesh only. None of the studies proves convergence of the
design-dependent selector or of the continuum problem.

[Reselected descent](../docs/assets/data/adaptive-descent-20261224/reselected.json)
· [Frozen descent](../docs/assets/data/adaptive-descent-20261224/frozen.json)
· [SLSQP](../docs/assets/data/adaptive-descent-20261224/sqp.json)
· [Projected L-BFGS-B](../docs/assets/data/adaptive-descent-20261224/projected-lbfgs.json)

```sh
ulimit -v 4194304
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
PY=build/reference-venv/bin/python
EXE=build/repo-serial/projection-bin/topd2
$PY benchmarks/adaptive_descent_reference.py --executable "$EXE" --output /tmp/reselected.json
$PY benchmarks/adaptive_descent_reference.py --freeze-selection --executable "$EXE" --output /tmp/frozen.json
$PY benchmarks/adaptive_sqp_reference.py --executable "$EXE" --output /tmp/sqp.json
$PY benchmarks/adaptive_projected_lbfgs.py --executable "$EXE" --output /tmp/lbfgs.json
```
