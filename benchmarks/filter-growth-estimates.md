# Structured density-filter growth forecast

Task [2.B.4](https://joconn819.github.io/TO_D2/plan.html#task-2-b-4) forecasts the exact number of nonzero CSR entries for the current radial filter, before allocating its neighborhood arrays. For a structured grid and integer cell offset \(\delta\), an entry is stored when the physical offset length is strictly below the filter radius. The number of rows contributing that offset is the product of \((n_i-|\delta_i|)\). Summing those contributions predicts the stored entries without constructing the CSR matrix. `tools/filter_growth.py` implements the same count for 2D and 3D meshes.

The filter constructors now perform the corresponding count before allocating neighborhood vectors and reject entry counts that cannot fit their signed 32-bit CSR offsets/indices. The 2D builder also searches only within the radius-bounded local stencil instead of scanning every cell for every row. This changes construction work from a full-grid scan per row to work proportional to the actual local candidate stencil. The normalized weights and row ordering are unchanged. `DensityFilterOnTheFly` is a low-storage reference implementation that keeps one row sum per cell and recomputes neighbor weights during each action. CPU Serial and CUDA tests compare its forward, transpose, and sensitivity actions with CSR in 2D and 3D to 1e-13, including boundary cells; the adjoint dot-product checks remain in place. Unit checks also verify rejection of oversized CSR neighborhoods before allocating neighbor arrays.

## Forecasts and measured counts

| Mesh | Domain | Radius policy | Predicted entries | Raw column + weight storage | Measurement |
|---|---|---|---:|---:|---|
| 512×256 | 2×1 | Fixed physical radius 0.01875 (4.8 cell widths) | 8,939,760 | 0.100 GiB | Matches archived 512×256 manifest exactly |
| 1024×512 | 2×1 | Same physical radius 0.01875 (9.6 cell widths) | 151,780,588 | 1.696 GiB | Forecast only; no large allocation/run performed |
| 1024×512 | 2×1 | Radius scaled with cell width, 0.009375 (4.8 cell widths) | 35,967,216 | 0.402 GiB | Forecast only |
| 2048×1024 | 2×1 | Fixed physical radius 0.01875 (19.2 cell widths) | 2,389,341,276 | 26.703 GiB | Rejected by 32-bit entry-index preflight; no allocation/run performed |
| 40³ | 1×1×1 | Radius 0.15 (6 cell widths) | 48,168,952 | 0.538 GiB | Matches an independent bounded row-by-row enumeration; no CSR allocation needed |
| 80³ | 1×1×1 | Same physical radius 0.15 (12 cell widths) | 3,065,696,576 | 34.262 GiB | Rejected by 32-bit entry-index preflight; no allocation/run performed |

The storage column counts only the persistent `int` column index and `double` weight arrays (12 bytes per entry); it excludes row offsets, design vectors, and temporary host/device copies. During construction, the peak can be higher because host vectors and Kokkos allocations overlap. The two fixed-radius refinement forecasts show why filter-neighbor growth needs to be predicted separately from cell and finite-element matrix growth. No 1024×512 or 80³ solve was attempted due to these storage forecasts.

The archived large 2D result reports 8,939,760 stored entries, exactly matching the forecast. For 3D, `python3 tools/filter_growth.py --cells 40 40 40 --lengths 1 1 1 --radius 0.15 --measure` enumerates each bounded row neighborhood and obtains 48,168,952, exactly matching the offset-multiplicity forecast. This independent count takes about 11 seconds and allocates no CSR arrays. The 3D on-the-fly filter needs 512,000 bytes (about 0.49 MiB) for row sums on that grid, versus 0.538 GiB for the CSR column and weight arrays alone. Task 2.C.2 has since wired model and case-file selection. Large paired optimization probes in task 2.C.3 now measure the resulting memory/runtime tradeoff; see [the C3 report](scale-option-probes-c3.md).

## Status and remaining integration

Task 2.B.4 is complete: pre-allocation neighbor/index forecasts, measured-count comparisons, bounded 2D construction, overflow guards, and a low-storage forward/transpose/sensitivity implementation are recorded and checked on CPU and CUDA. Keep the memory-heavy 80³ forecast preflight-only. Task 2.C.2 subsequently added the case-level selector and complete CPU/CUDA optimization comparisons. Task 2.C.3 now measures paired large-grid behavior; the storage mode remains a memory/runtime tradeoff rather than a universal performance recommendation.
