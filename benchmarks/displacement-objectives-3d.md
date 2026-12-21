# 3D point-displacement objectives

Generated 2×1×1 cantilevers support minimizing the magnitude of displacement
or its projection onto a normalized direction. Supply a normalized
`{x,y,z}` point and positive scale in `response.magnitude` or
`response.projection`. Projection also requires three direction components.
The optimizer minimizes the raw response divided by the scale.

The assembled and portable Q1 paths use a point-load adjoint. The assembled
Q2 path is available and remains unqualified.
At zero displacement magnitude the selected subgradient is zero. The current
case interface requires a single load, MMA, fixed SIMP, two-field density
filtering, and no additional response constraints, region roles, projection,
regularization, or warm start. The scale has displacement units.

Four-update 8×4×4 pilots reduce the projection from 14.8771 to 5.77525 and
the magnitude from 15.6034 to 6.33390. Independent sparse Q1 reanalysis agrees
within 1.9e-8 relative error on Serial and CUDA. These bounded pilots do not
establish convergence. A separate native directional finite-difference test
checks both responses with assembled and portable operators, including the
zero response on the clamp.

```bash
build/reference-venv/bin/python benchmarks/check_displacement_objectives_3d.py \
  --backend serial --executable build/repo-serial/projection-bin/topd2 \
  --output /tmp/displacement-3d-serial
ctest --test-dir build/repo-serial -R '^displacement_objective_3d_gradient$' --output-on-failure
```
