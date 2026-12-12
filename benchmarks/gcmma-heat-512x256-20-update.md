# Matched GCMMA/MMA continuation · 512×256 heat

This extends the four-update large-grid optimizer screen to a 20-update budget with a 0.01 design-change stop criterion. GCMMA and MMA use identical 512×256 meshes, Q1 NAND heat-conduction models, uniform sources, centered 20%-width sink patches, assembled CG-Jacobi solves, SIMP (p=3), two-field density filtering (radius 0.015625, four cell widths), 40% target volume, and 0.1 move limits. Both are CPU Serial runs under separate 4 GiB address-space caps and one-thread settings.

## Results

| Measure | GCMMA | MMA |
| --- | ---: | ---: |
| Optimization DoFs | 131,841 | 131,841 |
| Initial thermal compliance | 63.650207 | 63.650207 |
| Final thermal compliance | 11.270965 | 9.443152 |
| Final volume fraction | 0.400000 | 0.400000 |
| Gray fraction (0.1–0.9) | 0.5685 | 0.4037 |
| State solves / design evaluations | 62 / 62 | 21 / 21 |
| State iterations, min–max | 1,004–1,166 | 1,016–1,222 |
| Maximum recomputed true residual | 5.0063e−9 | 4.9886e−9 |
| Wall time | 216.64 s | 30.86 s |
| Peak host RSS | 264,744,960 B | 264,736,768 B |
| Stop | 20-update limit | 20-update limit |
| Final maximum design change | 0.1000 | 0.1000 |

Both methods preserve the volume target within 5.4e−14. Every state residual is below the large-CPU gate of 1e−8. GCMMA's maximum recomputed residual is 5.0063e−9, just above its requested 5e−9 solver tolerance; the slightly stricter MMA run stays below its request. GCMMA performs nearly three times as many state evaluations and takes about seven times as long in this comparison. MMA ends with lower compliance and gray fraction after the same number of updates, but both are still move-bound. These fixed-budget outcomes do not establish converged optimizer ranking.

![Matched 20-update GCMMA and MMA density fields for the 512 by 256 heat case](../docs/assets/data/gcmma-heat-512x256-20-update/method-comparison.svg)

The filter remains enabled in both cases. This run does not change the separately selected density-weighted sensitivity filter for BESO.

## Run records

The original and resolved cases, 21-row optimization histories, per-state linear-solve traces, timing JSON, GNU time logs, final VTUs, and scale manifests are archived under [`docs/assets/data/gcmma-heat-512x256-20-update/`](../docs/assets/data/gcmma-heat-512x256-20-update/) and [`docs/assets/data/mma-heat-512x256-20-update/`](../docs/assets/data/mma-heat-512x256-20-update/). The manifests record the case hashes, compiler and dependency versions, thread environment, residual summaries, wall time, and peak RSS.

Reproduce each run sequentially:

```sh
ulimit -v 4194304
export OMP_NUM_THREADS=1 DEAL_II_NUM_THREADS=1 KOKKOS_NUM_THREADS=1
python3 tools/scale_runner.py run cases/gcmma-heat-512x256-20-update.json \
  --executable build/repo-serial/topd2 --run-id gcmma-heat-512x256-20-update \
  --tier large_cpu \
  --output-dir docs/assets/data/gcmma-heat-512x256-20-update \
  --manifest-output docs/assets/data/gcmma-heat-512x256-20-update/scale-manifest.json
python3 tools/scale_runner.py run cases/mma-heat-512x256-20-update.json \
  --executable build/repo-serial/topd2 --run-id mma-heat-512x256-20-update \
  --tier large_cpu \
  --output-dir docs/assets/data/mma-heat-512x256-20-update \
  --manifest-output docs/assets/data/mma-heat-512x256-20-update/scale-manifest.json
```

The four-update pilot remains in the [initial comparison report](gcmma-heat-512x256-screen.md).
