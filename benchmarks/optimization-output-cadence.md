# Optimization-only output and inactive-work check (task 2.B.5)

## Paired optimization run

The normal and optimization-only protocols used the same archived 8×4 Q2 elasticity cantilever case, Serial backend, NAND formulation, direct solve, and four outer updates. Both completed with matching iteration histories and linear-solve histories (SHA-256 `2a656c7b084531273a8942e71df6a7bb4d30da2bf6851c6cd2b92affcbbfe3e5`). Initial compliance was 133.5302504034119, final compliance 74.9932844893129, and final volume fraction 0.4 in both runs.

| Measurement | Normal output | Optimization only |
| --- | ---: | ---: |
| Application output phase | 0.001086366 s | 0.000114756 s |
| Optimization loop | 0.013088983 s | 0.013789713 s |
| Peak host RSS | 66,764,800 B | 64,557,056 B |
| Runner wall time | 0.4503 s | 0.2576 s |
| Final density VTU | present | omitted |
| Realization and solid reanalysis artifacts | present | omitted |

These tiny-run timings and RSS are observations only; they do not establish a performance or memory improvement. Optimization-only skips the density writer, realization, and reanalysis. The model still computes and retains its cell-sized density because it is part of the optimization state. The code change reduces redundant nonprojected density views by aliasing equal fields, avoids unused projected-volume-gradient views, and only allocates 3D heat constraint sensitivity buffers when constraints are configured. Thus this check does not claim that all density storage can be disabled.

## Realize an archived field separately

A second run read the existing 16×16×32 elasticity density field (`docs/assets/data/elasticity-cantilever-16x16x32-realization/density.vtu`, SHA-256 `b06c272b623d5cdfd447a8f7725f776d37dc8aef368b549a60457d83acb75c16`) and generated the threshold mask and STL without rerunning optimization. It retained 3,560 voxels, took 0.38 s, and peaked at 45,244 KiB RSS. The output STL is watertight, manifold, consistently oriented, positive-volume, and its enclosed volume matches the thresholded voxel volume exactly.

## Reproducibility and checks

Archived manifests, histories, timing files, and outputs are under `docs/assets/data/optimization-output-cadence/`. The two scale manifests validate against `benchmarks/scale_manifest.schema.json`; all referenced artifacts are present. The independent field realization record, mask, STL, and GNU time report are in the `archived-field-realization` subdirectory.

The updated model targets built sequentially for CPU and CUDA-host. Four CUDA-host CTests passed: `elasticity_3d_cuda`, `elasticity_optimization_cuda`, `heat_3d_cuda`, and `heat_optimization_cuda`. The matching CPU Serial checks passed earlier: `elasticity_optimization_serial`, `heat_optimization_serial`, `elasticity_3d_serial`, and `heat_3d_serial`.

## Scope and next step

Task 2.B.5 verifies that output-specific work is skipped and that standalone realization can consume an archived valid field. Essential optimization density arrays remain. Next is task 2.C.1: build the compatibility matrix for selectable options across physics and dimensions.
