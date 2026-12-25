# Scale-aware MMA regularization in 3D

The opt-in `optimization.mma_scaled_regularization` scales the positive
regularization in each MMA approximation by the maximum absolute derivative
of its own objective or volume gradient. This makes the proposal insensitive
to independent changes of gradient units, within numerical tolerance.
The default remains unchanged. The option is restricted to unconstrained
3D cantilever compliance with MMA. When the change tolerance is enabled,
the option also requires projected stationarity, complementarity, volume
feasibility and completed continuation before stopping.

The optimizer unit test checks three successive proposals under independent
objective and volume rescaling on Serial and CUDA. Both full builds and
the scoped-constraint regression tests pass.

The 16×8×8 pilot reaches the combined stopping gate at update 53 on both
backends. The matched 64×32×32 runs both reach the 60-update cap.

| Run | Final objective | Maximum change | Stop |
| --- | ---: | ---: | --- |
| Large control | 0.28690094 | 0.1 | Iteration limit |
| Large scaled | 0.28690331 | 0.1 | Iteration limit |

Both large runs have volume error below 3e−13 and true linear residual below
1e−8. Each used 61 state solves. Peak RSS was 411,968 KiB for the control
and 411,484 KiB for the scaled run. These single-run timings do not establish
a performance advantage. The scale-aware update does not qualify the large
case. The historical archive has a different initial response, so the table
uses a fresh control with the same executable and scientific settings.

[Run evidence](../docs/assets/data/mma-scaled-3d-20261225/)
· [Matched audit](../docs/assets/data/mma-scaled-3d-20261225/large-audit.json)

```sh
ulimit -v 4194304
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 DEAL_II_NUM_THREADS=1 HWLOC_COMPONENTS=-gl
EXE=build/repo-serial/projection-bin/topd2
timeout 3600 python3 tools/topd2.py run cases/c3-ramp-continuation-60-mma-elasticity-3d-convergence.json --backend serial --executable "$EXE" --output-dir /tmp/control --no-realization
timeout 3600 python3 tools/topd2.py run cases/c3-mma-scaled-3d-large.json --backend serial --executable "$EXE" --output-dir /tmp/scaled --no-realization
python3 benchmarks/check_scaled_mma_3d.py /tmp/control /tmp/scaled --output /tmp/audit.json
```

## Independent stationarity audit

The opt-in scaled path now exports the final raw design. A fresh large run
reproduces the 60-update stop. Independent sparse Q1 assembly, RAMP
interpolation, robust projection, filter transpose and phase-field
regularization reproduce the final objective within 4.52e−13 relative and
volume within 1.99e−14 absolute. The independently recomputed state residual
is 9.90e−11 after 1,002 CG iterations.

The projected Lagrangian estimate divides the objective gradient by its
largest absolute component and fits a nonnegative volume multiplier using
a scalar search. The unit-step box-projected maximum residual is 0.09682,
with complementarity 6.99e−10. The large design therefore remains above
the 0.01 stationarity threshold as well as the 0.01 change threshold.
The 16×8×8 pilot gives 0.00675 stationarity at its 53-update stop.
These are local numerical estimates for the fixed discrete problem.
The scalar search uses a logarithmic bracket with bounded refinements.

[Audit evidence and compressed raw designs](../docs/assets/data/scaled-mma-kkt-20261225/)

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
D=docs/assets/data/scaled-mma-kkt-20261225
build/reference-venv/bin/python benchmarks/check_scaled_mma_3d_kkt.py \
  cases/c3-mma-scaled-3d-large.json "$D/large.design.csv.gz" "$D/large-summary.json"
```

## Coarse-to-fine initialization and line search

A 32×16×16 scaled-MMA run provides a raw design for trilinear transfer
to 64×32×32. The [transfer](prolong_scaled_mma_3d.py) verifies the source
mesh identity and final mapping, then restores the fine projected volume
with a convex combination toward a constant field. The restoration fraction
is 0.00209233. The fine run holds RAMP q at 2.4 from the start.

| Fine run | Objective | Projected stationarity | Final change | Stop |
| --- | ---: | ---: | ---: | --- |
| Uniform scaled MMA | 0.28690331 | 0.09682 | 0.1 | 60 updates |
| Transferred scaled MMA | 0.28681110 | 0.03375 | 0.1 | 60 updates |
| Transferred scaled MMA with line search | 0.28680493 | 0.11388 | 0.1 | 60 updates |

The transferred run improves the stationarity estimate, while the line
search does not. All three meet volume and state residual checks.
The transferred cases include a separate coarse solve and a fixed final
RAMP parameter, so their costs and initialization differ from the control.
The small combined scaled/line-search pilot stops at update 59 with
stationarity 0.00624. None of the fine runs meets the 0.01 gate.

[Warm audit](../docs/assets/data/scaled-mma-kkt-20261225/warm-audit.json)
· [Line-search audit](../docs/assets/data/scaled-mma-kkt-20261225/scaled-line-warm-audit.json)
· [Pilot audit](../docs/assets/data/scaled-mma-kkt-20261225/scaled-line-pilot-audit.json)

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 DEAL_II_NUM_THREADS=1 HWLOC_COMPONENTS=-gl
ulimit -v 4194304
EXE=build/repo-serial/projection-bin/topd2
PY=build/reference-venv/bin/python
python3 tools/topd2.py run cases/c3-mma-scaled-3d-coarse.json --backend serial --executable "$EXE" --output-dir /tmp/coarse --no-realization
$PY benchmarks/prolong_scaled_mma_3d.py /tmp/coarse/c3-mma-scaled-3d-coarse.design.json cases/c3-mma-scaled-3d-large.json /tmp/transferred.json --source-case cases/c3-mma-scaled-3d-coarse.json
# The warm cases use the archived, identically generated initial design.
python3 tools/topd2.py run cases/c3-mma-scaled-3d-warm.json --backend serial --executable "$EXE" --output-dir /tmp/warm --no-realization
python3 tools/topd2.py run cases/c3-mma-scaled-line-search-3d-warm.json --backend serial --executable "$EXE" --output-dir /tmp/line --no-realization
```
