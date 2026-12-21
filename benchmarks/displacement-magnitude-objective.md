# Point-displacement magnitude objective

A generated 2D cantilever can minimize the displacement norm at a normalized
point using `response.type = displacement_magnitude` and a
`response.magnitude` object containing `point` and positive `scale`.
The objective is the physical norm divided by the scale. Its adjoint load is
the derivative of the norm with respect to point displacement. At zero
displacement the implementation selects the zero subgradient.

The bounded path uses single-load NAND MMA, assembled or portable operators,
two-field density filtering and no other response constraints. Five updates
reduce the point magnitude from 75.425345 to 21.186851. Independent Q1
reanalysis agrees within 9.8e-9 relative error on Serial and CUDA. This pilot
does not establish convergence.

```bash
build/reference-venv/bin/python benchmarks/check_displacement_magnitude_objective.py \
  --backend serial --executable build/repo-serial/projection-bin/topd2 \
  --output /tmp/magnitude-serial
build/reference-venv/bin/python benchmarks/check_displacement_magnitude_objective.py \
  --backend cuda --executable build/repo-cuda/projection-bin/topd2 \
  --output /tmp/magnitude-cuda
```
