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

## Projected spectral gradient

A [projected spectral-gradient study](adaptive_projected_gradient.py)
uses a Barzilai–Borwein step estimate and Armijo backtracking on the
frozen mesh. It projects onto the volume equality and density bounds.
The study permits 240 state evaluations per fixture and checks a projected
residual of 1e−4 using the initial-compliance scaling. A new selection is
accepted only if it reduces the objective.

| Fixture | State evaluations | Frozen residual | Stop |
|---|---:|---:|---|
| Heat 2D | 104 | 7.44e−5 | Frozen stationary |
| Elasticity 2D | 240 | 2.77e−4 | Evaluation limit |
| Heat 3D | 240 | 3.97e−3 | Evaluation limit |
| Elasticity 3D | 29 | 7.64e−5 | Frozen stationary |

The [independent audit](../docs/assets/data/adaptive-descent-20261224/gradient-audit.json)
checks final frozen responses and stationarity, volume, objective monotonicity,
and uniform reanalysis against SciPy. The largest uniform-response relative
gap is 3.97e−13. The 3D elasticity uniform response is 234.00 versus 185.60
on the frozen mesh, illustrating why the frozen stationarity result does
not qualify the uniform problem.

[Full histories and designs](../docs/assets/data/adaptive-descent-20261224/projected-gradient.json)

```sh
$PY benchmarks/adaptive_projected_gradient.py --executable "$EXE" --output /tmp/gradient.json
$PY benchmarks/check_adaptive_gradient.py /tmp/gradient.json --executable "$EXE" --output /tmp/audit.json
```

## Case runner

The [fixed-patch case](../cases/local-heat-fixed-patch.json) switches from
adaptive selection to a specified fixed parent list at update 2. Set
`analysis_refinement.fixed_parents` to unique zero-based x-first parent
indices and schedule `fixed_patch` in `analysis_refinement.schedule`.
The case runner validates indices and records the selection in the history.
Checkpoint replay preserves the case identity and selection.

```sh
python3 tools/topd2.py run cases/local-heat-fixed-patch.json --backend serial \
  --executable build/repo-serial/projection-bin/topd2 --output-dir /tmp/fixed-patch
```

The example supplies a fixed list directly. It does not automatically capture
the previous adaptive iteration's selected parents. The history provides
those indices for use in a subsequent case.

## Uniform-gradient gate

The optional `relative_gradient_tolerance` on an `adaptive_energy`
schedule compares the filtered design gradient with the uniform Q1
reference. It uses the infinity norm of the difference divided by the
reference infinity norm. The selector doubles its ranked patch until both
the energy and gradient tolerances pass. At full refinement it uses the
uniform reference directly. The history records the gradient error when
the option is enabled. This requires a uniform solve at each selection.

The [six-update screen](../docs/assets/data/adaptive-gradient-gate-20261225.json)
compares energy tolerance 0.05 with and without a gradient tolerance of
0.02. Heat 2D grows from 44 to 81 analysis DoFs, and heat 3D grows
from 242 to 488 against 729 uniform DoFs. Elasticity 2D already uses
all 162 DoFs under the energy gate. Elasticity 3D grows from 741 to
2,187, the uniform count. The gate limits the measured gradient error
on this finite reference and does not certify continuum or optimized
convergence. Serial and CUDA-build tests check selection, replay and
invalid tolerances.

```sh
ulimit -v 4194304
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 build/reference-venv/bin/python \
  benchmarks/adaptive_gradient_gate.py \
  --executable build/repo-serial/projection-bin/topd2 --output /tmp/gradient-gate.json
```

## Uniform stationarity audit

The [uniform audit](../docs/assets/data/adaptive-descent-20261224/gradient-uniform-audit.json)
also evaluates the projected residual using the uniform-reference gradient.
For heat 2D it rises from 7.44e−5 on the frozen mesh to 0.00133 on the
uniform mesh. For elasticity 3D it rises from 7.64e−5 to 0.01348.
Neither frozen-stationary field passes the 1e−4 uniform gate. The
corresponding relative infinity-norm gradient differences are 7.58% and
27.74%. The 2D elasticity and 3D heat uniform residuals are 0.00111 and
0.00882. These checks concern the finite uniform reference.

## Uniform stopping fallback

The [bounded fallback](adaptive_uniform_stop.py) starts on the selected
patch and checks the uniform gradient when frozen stationarity reaches
1e−4. If the uniform residual fails, it continues on the uniform space.
The 240-state budget includes the initial selector's pilot and the final
uniform check. This fallback can lose the DoF savings of adaptation.

| Fixture | States | Uniform residual | Stop |
|---|---:|---:|---|
| Heat 2D | 204 | 6.53e−5 | Uniform stationary |
| Elasticity 2D | 240 | 0.00111 | Evaluation limit |
| Heat 3D | 240 | 0.00742 | Evaluation limit |
| Elasticity 3D | 75 | 8.68e−5 | Uniform stationary |

Both stationary cases switched to uniform analysis. The [independent
audit](../docs/assets/data/adaptive-uniform-stop-audit.json) checks
uniform responses and directional derivatives against sparse Q1 assembly.
The [designs and histories](../docs/assets/data/adaptive-uniform-stop.json)
retain the capped cases. These finite-reference results do not establish
adaptive continuum convergence.

```sh
ulimit -v 4194304
PY=build/reference-venv/bin/python
EXE=build/repo-serial/projection-bin/topd2
$PY benchmarks/adaptive_uniform_stop.py --executable "$EXE" --output /tmp/uniform-stop.json
$PY benchmarks/check_adaptive_uniform_stop.py /tmp/uniform-stop.json --executable "$EXE" --output /tmp/uniform-stop-audit.json
```

## Uniform SQP fallback

A [second bounded screen](adaptive_uniform_sqp.py) takes ten adaptive
projected steps, then solves the uniform problem with an explicit volume
equality using SLSQP. The subproblem has a 120-iteration cap within the
240-state budget. The 2D elasticity and 3D heat cases stop at the
iteration cap after 137 and 136 states. Their uniform projected residuals
are 0.0002012 and 0.0014651, respectively, above 1e−4. The
[independent audit](../docs/assets/data/adaptive-uniform-sqp-audit.json)
checks the responses and directional derivatives. The
[fields and histories](../docs/assets/data/adaptive-uniform-sqp.json)
retain the capped results.
