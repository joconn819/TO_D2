# Case-level CSR / on-the-fly filter storage (task 2.C.2)

## Implementation

`optimization.filter_storage` now accepts `csr` (default) and `on_the_fly`. `tools/topd2.py` forwards the selected value to the app; case validation rejects other values before app launch. The app passes the selector into the optimization filter wrappers used by elasticity and heat in both 2D and 3D. Direct model API callers retain CSR by default. Density evaluation helpers outside the optimization loop keep their existing default behavior.

When selected, each wrapper constructs `DensityFilterOnTheFly` and returns before allocating the CSR offsets, columns, and weights. The on-the-fly implementation stores one row sum per cell, recomputes stencil weights during forward, transpose, density-bound, and sensitivity actions, and reports zero stored CSR neighbor entries. The optimization summary and resolved case both record the chosen storage. Invalid storage values produce an `optimization.filter_storage must be csr or on_the_fly` preflight error.

## Four physics / dimension integration cases

The expanded small integration matrix added one `on_the_fly` case for each pair. Each was run with the CUDA-enabled executable on Serial and CUDA, with an 8 GiB per-process cap, then compared against the matching archived CSR case with all other settings held fixed.

| Case | Serial history difference vs CSR | CUDA history difference vs CSR | Density VTU |
| --- | ---: | ---: | --- |
| 2D elasticity cantilever | 0 | 2.274e-12 | Float32 values identical |
| 3D elasticity cantilever | 0 | 6.395e-14 | Float32 values identical |
| 2D heat volume-to-sink | 0 | 1.776e-15 | Float32 values identical |
| 3D heat volume-to-sink | 0 | 1.776e-15 | Float32 values identical |

The 28-case suite was run from base commit `ec46d45` with the working-tree changes included in its source fingerprint. It finished in 32.12 s: 28/28 Serial runs, 26/28 CUDA runs (two expected Serial-only native `matrix_free_cpu` skips), and 26/26 CPU/CUDA parity checks. The new selected-storage cases each resolved as `on_the_fly`, reported zero stored CSR entries, and passed output checks. The maximum CPU/CUDA history difference over the whole suite was 4.887e-10. These are switch and backend-parity checks on tiny meshes, not scale or performance claims.

## Focused verification

- `density_filter_serial` and `density_filter_3d_serial`: pass. Tests compare the CSR wrapper, the explicitly constructed on-the-fly reference, and the selectable on-the-fly wrapper; they check forward, transpose, sensitivity, bounds, and adjoint identities.
- `density_filter_cuda` and `density_filter_3d_cuda`: pass with CUDA device 0.
- `python3 -m unittest tests.test_case_config tests.test_topd2_runner -q`: 107 tests pass, including default selection, accepted `on_the_fly`, invalid values, and runner forwarding.
- All four case inputs are `cases/test-filter-storage-{elasticity,heat}-{2d,3d}.json`. Full outputs and summary are archived under `docs/assets/data/optimization-case-option-matrix-28/`.

## Scope

This completes the case-level storage selector portion of task 2.C.2. CSR remains the default. The low-storage path trades neighbor-array storage for repeated weight and distance calculations; these smoke runs do not establish which backend is faster at scale. The wider Stage 2 combination and convergence studies remain ahead.
