# Bounded regularization comparison

The screen compares fixed weights 0.01 and 0.03 with a linear schedule
from 0.01 to 0.03 over ten updates. It uses gradient, double-well and
phase-field penalties with length scale 0.2. All cases use OC, volume
fraction 0.4, and the same filter within each physics and dimension.
The 2D grid has 32 cells and the 3D grid has 128 cells. Each run is capped
at 20 updates.

The reported response subtracts the regularization term from the
penalized objective using the exported physical density. The archive
records both quantities, gray fraction, volume and final design change.
Compare responses within the same physics and dimension.

## Results

All 36 cases completed on Serial and CUDA. The largest scaled response
difference was 2.05e−14. Gray fractions ranged from 0.96875 to 1.0.
Every case reached the update cap with nonzero design change.

For 3D elasticity, the phase-field responses were 0.321427 for the low
weight, 0.321680 for the high weight and 0.321690 for the schedule.
All three had gray fraction 0.96875. These short screens do not establish
convergence or a preferred weight.

## Reproduce

The [archive](../docs/assets/data/regularization-sweep-20261221/) contains
both reports and executable hashes.

```sh
build/reference-venv/bin/python benchmarks/regularization_sweep.py \
  --executable "$PWD/build/repo-serial/projection-bin/topd2" \
  --backend serial --iterations 20 --output /tmp/regularization-serial.json
build/reference-venv/bin/python benchmarks/regularization_sweep.py \
  --executable "$PWD/build/repo-cuda/projection-bin/topd2" \
  --backend cuda --iterations 20 --compare /tmp/regularization-serial.json \
  --output /tmp/regularization-cuda.json
```

Set the CUDA toolkit library path when running the CUDA executable.
Each case has a 60-second timeout and the script limits the iteration
budget to 50 updates.
