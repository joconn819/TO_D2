# Separate stress and displacement states on L brackets

The [independent reference](scoped_l_bracket_reference.py) uses a true-notch
2D bracket and a 0.2 m thick 3D extrusion. Downward traction defines the
stress state. Horizontal traction on the same patch defines the displacement
state. The two right-hand sides are solved separately with the same stiffness
factorization. Each constraint has its own adjoint and gradient. The optimizer
minimizes physical volume under two separate KS inequalities.

These are illustrative adaptations. The reference uses a normalized
cell-density filter, a 0.05 raw-density lower bound, and an unnormalized
log-sum-exp bound with parameter 40. It does not implement the source
continuation or native Gmsh optimization. The stress is relaxed center von
Mises stress outside the boundary exclusion region. The displacement is
the positive horizontal component over free nodes.

| Grid | Stress limit | Displacement limit | Volume | Stress utilization | Displacement utilization | KS residuals |
| --- | ---: | ---: | ---: | ---: | ---: | --- |
| 20×20 | 70 | 0.003 | 0.42737 | 0.91486 | 0.96761 | 0.000467, 0.000064 |
| 20×20×2 | 250 | 0.0018 | 0.68027 | 0.95971 | 0.94534 | 0.000120, 0.000008 |

Both screens reach the 70-iteration limit. The sampled maxima satisfy the
limits, while the conservative KS residuals remain slightly positive.
Stationarity is unqualified. The scaled 3D limits are illustrative and differ
from the 2D limits. With the 2D limits, the 3D solid starts at stress
utilization 2.4154; its 100-evaluation screen retains an infeasible field.
Directional gradient checks pass within 3.9e−7 relative. Tests also double
the stress load and verify that displacement is unchanged.

## Feasibility restoration

An optional restoration reserves up to 17 evaluations within the same
100-evaluation budget. It bisects the blend toward the solid field until
both KS residuals are negative. This requires a feasible solid anchor.

| Grid | Evaluations | Volume | Stress KS residual | Displacement KS residual |
| --- | ---: | ---: | ---: | ---: |
| 20×20 | 99 | 0.427529 | −3.45e−6 | −9.52e−4 |
| 20×20×2 | 89 | 0.680305 | −3.10e−7 | −1.17e−6 |

Both restored fields pass the two KS bounds and state residual checks.
The restoration fractions are 0.00027466 and 0.00010681. Both underlying
SLSQP runs reach 70 iterations. These fields demonstrate feasibility for
the reference constraints, with stationarity still unqualified.

[2D restored field](../docs/assets/data/scoped-l-bracket-20261225/2d-restored.json)
· [3D restored field](../docs/assets/data/scoped-l-bracket-20261225/3d-restored.json)

```sh
$PY benchmarks/scoped_l_bracket_reference.py --grid 20 --restore --output /tmp/bracket-2d-restored.json
$PY benchmarks/scoped_l_bracket_reference.py --grid 20 --depth-cells 2 \
  --stress-limit 250 --displacement-limit .0018 --restore --output /tmp/bracket-3d-restored.json
```

[2D field](../docs/assets/data/scoped-l-bracket-20261225/2d.json)
· [3D scaled field](../docs/assets/data/scoped-l-bracket-20261225/3d-scaled.json)
· [3D source-limit screen](../docs/assets/data/scoped-l-bracket-20261225/3d-source-limits.json)

```sh
ulimit -v 4194304
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
PY=build/reference-venv/bin/python
$PY benchmarks/scoped_l_bracket_reference.py --grid 20 --output /tmp/bracket-2d.json
$PY benchmarks/scoped_l_bracket_reference.py --grid 20 --depth-cells 2 \
  --stress-limit 250 --displacement-limit .0018 --output /tmp/bracket-3d.json
$PY -m unittest discover -s tests -p test_scoped_l_bracket_reference.py
```

## Stationarity checks

The [field checker](check_scoped_l_bracket_kkt.py) reassembles the two states,
fits nonnegative multipliers on interior variables, and reports the maximum
box-projected Lagrangian residual. It scales the volume gradient by its largest
absolute component and scales each constraint Jacobian similarly. Constraints
within 0.001 of active are included in the fit.

The restored 2D and 3D fields have stationarity estimates 0.5024 and 0.6216.
Complementarity estimates are 0.00124 and 8.45e−6. These estimates do not
qualify stationarity. A separate screen scaling the SLSQP objective by the
active cell count stopped at 83 optimization evaluations with worse feasible
volumes, 0.60986 and 0.76316. Its stationarity estimates are 0.95. Objective
scaling is therefore left off by default.

[2D KKT](../docs/assets/data/scoped-l-bracket-20261225/2d-kkt.json)
· [3D KKT](../docs/assets/data/scoped-l-bracket-20261225/3d-kkt.json)
· [2D scaled field](../docs/assets/data/scoped-l-bracket-20261225/2d-scaled-objective.json)
· [3D scaled field](../docs/assets/data/scoped-l-bracket-20261225/3d-scaled-objective.json)
· [2D scaled KKT](../docs/assets/data/scoped-l-bracket-20261225/2d-scaled-objective-kkt.json)
· [3D scaled KKT](../docs/assets/data/scoped-l-bracket-20261225/3d-scaled-objective-kkt.json)

```sh
$PY benchmarks/check_scoped_l_bracket_kkt.py \
  docs/assets/data/scoped-l-bracket-20261225/2d-restored.json --output /tmp/kkt.json
```
