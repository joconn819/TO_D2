# Regularization weight continuation

Heat and elasticity optimization in 2D and 3D support a linear schedule
for the gradient, double-well and phase-field regularization weights.
Set `optimization.regularization_weight` to the initial positive weight,
`regularization_weight_final` to the final positive weight, and
`regularization_continuation_iterations` to the number of updates.
At iteration zero the initial weight applies. The weight reaches the final
value after the selected number of updates and stays there. Omitting the
final weight and iteration count retains the fixed-weight behavior.

The history CSV includes `regularization_weight` for each evaluated design.
The length scale remains fixed. Existing optimizer and checkpoint
compatibility restrictions still apply.

The [verification script](../tests/check_regularization_continuation.py)
compares the first scheduled update with a fixed-weight control. It
reconstructs the expected objective difference from the exported density
for all three penalties, both physics and dimensions. It also checks that
the schedule stays at its final value.
The [verification archive](../docs/assets/data/regularization-continuation-20261221/)
contains results from both backends and executable hashes.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 DEAL_II_NUM_THREADS=1 KOKKOS_NUM_THREADS=1 \
  build/reference-venv/bin/python tests/check_regularization_continuation.py \
  --executable "$PWD/build/repo-serial/projection-bin/topd2" --backend serial
```

Repeat with the CUDA build and `--backend cuda`.
