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

## Large-grid output checks

All 12 Serial runs used two OC updates with SIMP p=3, beta 2, 3 and 4,
and thresholds 0.6, 0.5 and 0.4. Each grid used the same input for the
three output choices apart from the run name and field. Reconstructing
the offset projections from the saved intermediate field gives a maximum
absolute difference of 5.43e-8 or less. Each final gray fraction agrees
with the fraction of exported cells strictly between 0.1 and 0.9.
All other CSV history entries match exactly across output choices.

| Case | Mean eroded | Mean intermediate | Mean dilated |
|---|---:|---:|---:|
| Elasticity 512×256 | 0.162477 | 0.266952 | 0.400000 |
| Elasticity 64×32×32 | 0.162855 | 0.268026 | 0.400000 |
| Heat 512×256 | 0.173498 | 0.277581 | 0.400000 |
| Heat 40×40×40 | 0.153371 | 0.262809 | 0.400000 |

All 60 solves pass the recomputed residual check, with maximum 4.98e-9.
The largest peak app RSS was 262.21 MiB or less and the longest app
time was 58.02 seconds. Each runner was limited to 360 seconds and
4 GiB. These checks cover normal output without solid extraction. They
stop at the iteration cap and make no convergence claim.

[Field checks and uncompressed VTU hashes](../docs/assets/data/c3-projection-fields-20261221/fields.json)
and [resource records](../docs/assets/data/c3-projection-fields-20261221/summary.json)
are archived with the histories, manifests and gzip-compressed VTUs.

```sh
python3 tools/c3_run_schedule.py cases/c3-projection-fields /tmp/c3-fields \
  --executable build/repo-serial/projection-bin/topd2 --output-cadence normal
build/reference-venv/bin/python tools/c3_projection_fields.py /tmp/c3-fields /tmp/c3-fields-archive
```
