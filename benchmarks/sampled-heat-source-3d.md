# Layered sampled heat sources in 3D

## Input contract

The case runner now accepts `load.sampled_source` for a generated 3D heat box as well as the existing 2D rectangle path. A 2D CSV remains one `y`-by-`x` grid. A 3D CSV is a stack of such grids ordered from low to high `z`; one blank line separates each slab. Values use `[z][y][x]` order and are trilinearly interpolated over the unit cube. Inputs require at least two samples on every axis, finite nonnegative values, no quoted fields, no more than 4,096 total values, and no more than 256 KiB. The runner copies the CSV beside the run records and points the solver at that archived copy. Sampled inputs remain limited to a single heat load on generated meshes.

## Integration evidence

The new 2×2×2 cantilever-free heat smoke case uses a 2×2×2 sampled source grid and one optimization update. Kokkos Serial and CUDA runs have identical initial responses (35.360718696721491) and differ by 1.1e−14 in their final responses (29.33095726532332 and 29.33095726532331). Both retain volume fraction 0.5 and use the same 0.1 design move. A matched run without the sampled grid has response 0.024826216484607731 initially and 0.020154353059209904 after its update, confirming that the copied sampled input affects the solve. This tiny run verifies parsing, interpolation wiring, archiving, and backend parity; it is not a converged design or an academic benchmark.

The host interpolation checks cover a trilinear field and out-of-domain rejection on both backend test invocations. The focused `heat_optimization_serial`, `heat_optimization_cuda`, `test_case_config`, and `test_topd2_runner` checks pass. Run traces, resolved cases, source copies, and timing records are archived under [`docs/assets/data/heat-sampled-source-3d/`](../docs/assets/data/heat-sampled-source-3d/).

## Remaining limits

The sample coordinates span the normalized unit cube. General physical bounds, nonuniform sample coordinates, imported meshes, multiple sampled load cases, elasticity load fields, and sampled material fields are not covered. The 4,096-sample cap deliberately bounds per-run input size and interpolation work.

