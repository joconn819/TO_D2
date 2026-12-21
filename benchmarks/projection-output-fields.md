# Selecting robust density fields

In a generated robust three-field case, use the following sections to
choose a projection for reporting and extraction. The compiled option is
`--projection-output-field eroded`. Omission retains the intermediate
projection. A non-robust case rejects an explicit choice.

```json
{
  "optimization": {
    "design_filter": "three_field_projected",
    "projection_mode": "robust_three_field",
    "projection_threshold": 0.5,
    "projection_threshold_offset": 0.1
  },
  "outputs": {"density_field": "final", "projection_field": "eroded"}
}
```

The PDE uses the eroded projection. The volume bound uses the dilated
projection and regularization uses the intermediate projection. Only
the selected density, gray fraction and extracted geometry change. The
optimization summary lists those assignments in `projection_fields`.
The volume and realization records have separate `projection_field`
labels. When a saved VTU has a neighboring optimization summary, the
runner rejects replay with a conflicting field. A standalone VTU without
its summary relies on the field identified in the input case.

## Verification

Four small, two-update cases use beta continuation from 2 to 4. The check
inverts the exported intermediate field and evaluates the smooth Heaviside
formula at both offset thresholds. It compares response and volume
histories across choices, measures grayness directly from the VTU,
checks the default, rejects mislabeled replay, and compares the STL,
record and profile or mask from saved and in-memory extraction byte for byte.

| Case | Mean eroded density | Mean intermediate density | Mean dilated density |
|---|---:|---:|---:|
| Elasticity 12×8 | 0.15942 | 0.26523 | 0.40000 |
| Elasticity 8×4×4 | 0.15805 | 0.26414 | 0.40000 |
| Heat 24×16 | 0.16104 | 0.26765 | 0.40000 |
| Heat 8×4×4 | 0.15171 | 0.26100 | 0.40000 |

For the heat cases a threshold of 0.2 retains 140, 202 and 254 cells
in 2D and 48, 64 and 84 cells in 3D, in the same field order. All six
solids pass heat balance. The generated heat varies with the retained
volume, so compliance differences alone cannot rank these solids. The
elasticity checks use a low threshold of 0.005 to retain the entire box
for all three choices. At 0.1 the 2D eroded and intermediate and the 3D
eroded cases disconnect in a separate Serial screen. The purpose of this
fixture is to check field selection and provenance.

```sh
ulimit -v 4194304
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 DEAL_II_NUM_THREADS=1 KOKKOS_NUM_THREADS=1
for backend in serial cuda; do
  build/reference-venv/bin/python tests/check_projection_output_fields.py \
    --executable "build/repo-$backend/projection-bin/topd2" --backend "$backend"
done
```

Serial and CUDA each pass all four comparisons. The largest projection
error is 4.89e-8, including VTU Float32 precision. All reported field
means agree between the two backends. The [archive](../docs/assets/data/projection-output-fields-20261221/)
contains the checks and executable hashes.
