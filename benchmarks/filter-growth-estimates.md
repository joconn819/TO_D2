# Structured density-filter growth forecast

Task [2.B.4](https://joconn819.github.io/TO_D2/plan.html#task-2-b-4) forecasts the exact number of nonzero CSR entries for the current radial filter, before allocating its neighborhood arrays. For a structured grid and integer cell offset \(\delta\), an entry is stored when the physical offset length is strictly below the filter radius. The number of rows contributing that offset is the product of \((n_i-|\delta_i|)\). Summing those contributions predicts the stored entries without constructing the CSR matrix. `tools/filter_growth.py` implements the same count for 2D and 3D meshes.

The filter constructors now perform the corresponding count before allocating neighborhood vectors and reject entry counts that cannot fit their signed 32-bit CSR offsets/indices. The 2D builder also searches only within the radius-bounded local stencil instead of scanning every cell for every row. This changes construction work from a full-grid scan per row to work proportional to the actual local candidate stencil. The normalized weights and row ordering are unchanged. Unit checks retain the small 2D/3D entry-count references (49 and 96), transpose identities, and verify that oversized neighborhoods are rejected before the neighbor arrays are built.

## Forecasts and measured counts

| Mesh | Domain | Radius policy | Predicted entries | Raw column + weight storage | Measurement |
|---|---|---|---:|---:|---|
| 512×256 | 2×1 | Fixed physical radius 0.01875 (4.8 cell widths) | 8,939,760 | 0.100 GiB | Matches archived 512×256 manifest exactly |
| 1024×512 | 2×1 | Same physical radius 0.01875 (9.6 cell widths) | 151,780,588 | 1.696 GiB | Forecast only; no large allocation/run performed |
| 1024×512 | 2×1 | Radius scaled with cell width, 0.009375 (4.8 cell widths) | 35,967,216 | 0.402 GiB | Forecast only |
| 2048×1024 | 2×1 | Fixed physical radius 0.01875 (19.2 cell widths) | 2,389,341,276 | 26.703 GiB | Rejected by 32-bit entry-index preflight; no allocation/run performed |
| 40³ | 1×1×1 | Radius 0.15 (6 cell widths) | 48,168,952 | 0.538 GiB | Forecast only; archived run predates neighbor-count reporting |
| 80³ | 1×1×1 | Same physical radius 0.15 (12 cell widths) | 3,065,696,576 | 34.262 GiB | Rejected by 32-bit entry-index preflight; no allocation/run performed |

The storage column counts only the persistent `int` column index and `double` weight arrays (12 bytes per entry); it excludes row offsets, design vectors, and temporary host/device copies. During construction, the peak can be higher because host vectors and Kokkos allocations overlap. The two fixed-radius refinement forecasts show why filter-neighbor growth needs to be predicted separately from cell and finite-element matrix growth. No 1024×512 or 80³ solve was attempted due to these storage forecasts.

The archived large 2D result reports 8,939,760 stored entries, exactly matching the forecast. Existing 3D 40³ archives were generated before filter-neighbor counts were recorded, so a measured large-3D count comparison is still missing. Small CPU and CUDA tests confirm the exact count and rejection logic in both dimensions, but do not validate a scalable low-storage operator.

## Remaining work

This task remains in progress. The forecast identifies a storage limit under fixed physical-radius refinement. Next, add a separately selectable stencil or on-the-fly traversal that avoids storing every neighbor, then compare its filter values and transpose action against the current CSR reference. Keep the memory-heavy 80³ forecast as a preflight-only case until that alternative is qualified.
