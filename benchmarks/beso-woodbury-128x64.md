# Larger-mesh BESO Woodbury validation

## Scope

This is a larger-mesh validation of the assembled-Q1 Woodbury finite-variation diagnostic from the [64×32 report](beso-woodbury-multistate.md). The density-weighted one-field sensitivity filter remains selected. Woodbury estimates are recorded after the existing BESO update and do not affect move selection, volume, connectivity, or realization.

The case is a 128×64 plane-strain cantilever with a centered 20%-height load patch, 40% target volume, linear SIMP, assembled Q1 elasticity, and 0.15 m physical sensitivity-filter radius. It runs 55 updates and samples eight legal candidate swaps at updates 31, 41, and 51. Update 31 is development data; updates 41 and 51 are held out. The analysis has 16,770 global DoFs.

## Held-out accuracy

Across 16 held-out swaps, CPU and CUDA-selected runs both have 100% sign accuracy, mean within-state Spearman rank correlation 1.000, zero top-candidate regret, and maximum absolute Woodbury/direct difference below 1.56e−10. CPU mean absolute error is 1.53e−11. Candidate identities match across backends. The largest CPU/CUDA difference is 2.35e−12 for Woodbury changes; final objective differs by 1.42e−14. The realized STL files are byte-identical.

| Backend selection | Woodbury factorization | Woodbury local updates | Direct candidate reanalysis | Whole run wall | Peak host RSS |
| --- | ---: | ---: | ---: | ---: | ---: |
| CPU Serial | 0.134 s | 2.342 s | 4.095 s | 25.10 s | 148,600 KiB |
| CUDA Kokkos design backend | 0.135 s | 2.282 s | 4.069 s | 25.51 s | 339,408 KiB |

For the 16 held-out candidates, including one factorization at each of two sampled states, Woodbury takes 2.476 s on CPU versus 4.095 s for direct candidate reanalysis. This timing is specific to the frozen candidate shortlist and system. Both runs used one thread and an 8 GiB virtual-memory cap. The FE assembly and PDE solves remain host-side; the CUDA selection covers Kokkos design operations. RSS excludes GPU device allocations.

The thresholded 55-update solid retains exactly 3,276 cells (0.399902 volume fraction), forms one four-neighbor component, and exports a watertight STL. Independent solid-only reanalysis returns compliance 3.09443, relative free residual 2.94e−10, and vertical force imbalance 2.15e−11. Its perimeter per solid cell is 0.298 and the p90 member-width proxy is 21 cells (about one cell of raster uncertainty). This is a coherent filtered realization, but the wide upper-tail members and fixed-budget stopping mean it does not pass the topology-quality gate. The <a href="../docs/assets/data/beso-woodbury-128x64/filtered-topology.png">thresholded topology image</a> and <a href="../docs/assets/data/beso-woodbury-128x64/topology-metrics.json">metrics</a> are archived. The Woodbury estimator remains diagnostic-only and has not been shown to improve the realized topology.

## Reproduction

```sh
ulimit -v 8388608
OMP_NUM_THREADS=1 python3 tools/topd2.py run cases/beso-woodbury-128x64.json \
  --executable build/repo-serial/topd2 --backend serial \
  --output-dir build/repo-serial/case-runs/beso-woodbury-128x64
OMP_NUM_THREADS=1 python3 tools/topd2.py run cases/beso-woodbury-128x64.json \
  --executable build/repo-cuda-host/topd2 --backend cuda \
  --output-dir build/repo-cuda-host/case-runs/beso-woodbury-128x64
python3 benchmarks/summarize_beso_woodbury.py \
  --cpu-prefix build/repo-serial/case-runs/beso-woodbury-128x64/beso-woodbury-128x64-55 \
  --cuda-prefix build/repo-cuda-host/case-runs/beso-woodbury-128x64/beso-woodbury-128x64-55
```

Both backend records and the resolved case are archived in [`docs/assets/data/beso-woodbury-128x64/`](../docs/assets/data/beso-woodbury-128x64/). The machine-readable summary contains state-by-state accuracy and timing data.

## Limits and next work

The result extends direct-oracle agreement from 64×32 to 128×64 for one 2D elasticity cantilever, Q1, one load, and the existing density-weighted BESO shortlist. It does not qualify larger direct factorizations, other geometries, Q2, 3D, heat, or a move-ranking change. Before estimator-guided moves, compare multiple initial designs and equal-volume realized-solid compliance, connectivity, attachment retention, perimeter, and member-width metrics against the current filtered reference. Keep the unfiltered field as the known degraded comparison.
