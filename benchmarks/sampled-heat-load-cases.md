# Per-load sampled heat source grids

## Scope

Heat load cases can now define their own `sampled_source` CSV, alongside their existing scalar heat source and named source regions. This allows each state in a weighted-sum or worst-case objective to use a different spatial field. The CSV uses the same generated-mesh interpolation contract as top-level sampled sources: bilinear interpolation for 2D, trilinear interpolation for 3D, and at most 4,096 finite nonnegative values. Quoted CSV fields and malformed grids are rejected during case validation. Each file is copied into the run directory, recorded by basename in the resolved case, and passed to the application by absolute path for its matching load case.

## Small CPU and CUDA integration

[`heat-sampled-load-cases-2d.json`](../cases/heat-sampled-load-cases-2d.json) uses a 4×4 generated rectangle with two 2×2 source grids. One field is hot on the left and the other on the right. A single Serial and CUDA optimization update completed under 4 GiB virtual-memory caps. Serial peaked at 63,868 KiB and CUDA at 287,228 KiB. Both copied CSVs appear in each archive and the compiled application reports a separate response for each load:

| Load | Weight | Initial response | Final response, CPU | Final response, CUDA |
| --- | ---: | ---: | ---: | ---: |
| `left-hot` | 0.5 | 0.7737709 | 0.4905765 | 0.4905765 |
| `right-hot` | 0.5 | 1.5682098 | 1.2188957 | 1.2188957 |
| Weighted sum | — | 1.1709904 | 0.8547361 | 0.8547361 |

Across the histories, the largest CPU/CUDA objective difference is 4.44e−16, the largest per-load response difference is 6.66e−16, and the exported density fields match exactly. The CUDA application build used the cached CUDA 13.3 toolkit and ran on the RTX 4060 Laptop GPU.

This one-update run verifies independent source parsing, archive copying, and load aggregation. It reached the iteration cap and is not convergence or benchmark-quality evidence.

## Verification and reproduction

The focused Python suite passed 144 tests across case validation and the runner. Incremental Serial and CUDA application builds succeeded with one build job under an 8 GiB virtual-memory cap. Reproduce the Serial integration with:

```sh
ulimit -v 4194304
python3 tools/topd2.py run cases/heat-sampled-load-cases-2d.json \
  --executable build/repo-serial/topd2 \
  --output-dir build/heat-sampled-load-cases-2d-serial-reproduction
```

The archived Serial resolved case, histories, solver trace, copied CSVs, timing record, and GNU time report are in [`docs/assets/data/heat-sampled-load-cases-2d/`](../docs/assets/data/heat-sampled-load-cases-2d/). CUDA records are in the [`cuda/` subdirectory](../docs/assets/data/heat-sampled-load-cases-2d/cuda/). This one-update run verifies independent source parsing, archive copying, and load aggregation. It reached the iteration cap and is not convergence or benchmark-quality evidence.
