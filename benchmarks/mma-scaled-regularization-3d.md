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
