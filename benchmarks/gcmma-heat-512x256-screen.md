# Matched GCMMA/MMA heat screen · 512×256

This Stage 2.C.3 screen compares GCMMA and MMA on the same 512×256 2D heat problem. Both use Q1, NAND, CPU Serial, assembled CG-Jacobi, SIMP (p=3), a two-field density filter with a physical radius of 0.015625 (four cell widths), a 40% volume target, 0.1 move limit, and four outer updates. The uniform heat source and centered 20%-width sink patch are shared. The filtered mapping remains enabled in both runs.

## Results

| Measure | GCMMA | MMA |
| --- | ---: | ---: |
| Optimization DoFs | 131,841 | 131,841 |
| Initial thermal compliance | 63.650207 | 63.650207 |
| Final thermal compliance | 30.338188 | 22.575047 |
| Final volume fraction | 0.400000 | 0.400000 |
| Gray fraction (0.1–0.9) | 1.0000 | 0.9316 |
| State solves / design evaluations | 15 / 15 | 5 / 5 |
| State iterations, min–max | 1,113–1,166 | 1,094–1,166 |
| Maximum recomputed true residual | 4.9501e−9 | 4.9886e−9 |
| Wall time | 56.65 s | 8.02 s |
| Peak host RSS | 264,859,648 B | 264,855,552 B |
| Stop | Four-update limit | Four-update limit |

Both runs keep the volume within 1.0e−12 of its target and satisfy the 5e−9 linear-residual request. GCMMA performs three times as many state evaluations in this screen and takes about seven times as long. MMA ends with lower thermal compliance and a slightly lower gray fraction, but both reach the 0.1 move limit on every update. This small fixed-budget screen does not rank converged optimizer quality; longer runs, repeated starts, and independent final-state verification remain open.

![Matched four-update density fields for GCMMA and MMA on the 512 by 256 heat case](../docs/assets/data/gcmma-heat-512x256-screen/method-comparison.svg)

The density-weighted sensitivity filter selected for BESO is a separate mapping and remains unchanged. The filtered BESO reference presents a coherent truss-like load path; its binary component and member-width qualification remains open.

## Reproduction and archive

Run each case sequentially under a 4 GiB address-space limit with one thread:

```sh
ulimit -v 4194304
export OMP_NUM_THREADS=1 DEAL_II_NUM_THREADS=1 KOKKOS_NUM_THREADS=1
python3 tools/scale_runner.py run cases/gcmma-heat-512x256-screen.json \
  --executable build/repo-serial/topd2 --run-id gcmma-heat-512x256-screen \
  --tier large_cpu \
  --output-dir docs/assets/data/gcmma-heat-512x256-screen \
  --manifest-output docs/assets/data/gcmma-heat-512x256-screen/scale-manifest.json
python3 tools/scale_runner.py run cases/mma-heat-512x256-gcmma-match.json \
  --executable build/repo-serial/topd2 --run-id mma-heat-512x256-gcmma-match \
  --tier large_cpu \
  --output-dir docs/assets/data/mma-heat-512x256-gcmma-match \
  --manifest-output docs/assets/data/mma-heat-512x256-gcmma-match/scale-manifest.json
```

The archives at [`gcmma-heat-512x256-screen/`](../docs/assets/data/gcmma-heat-512x256-screen/) and [`mma-heat-512x256-gcmma-match/`](../docs/assets/data/mma-heat-512x256-gcmma-match/) contain the original and resolved cases, histories, linear-solve traces, timing, resource reports, density VTUs, and manifests. The GCMMA phase in the linear-solve trace records each actual conservative-candidate FE evaluation. This run exposed and fixed a scale-runner validation gap for that valid phase. The manifests record GCC 15.2.0, deal.II 9.9.0-pre, Kokkos 5.3.1, thread counts, and case hashes; they also retain the worktree-dirty indicator present during this archival screen. The longer matched run is documented in the [20-update continuation](gcmma-heat-512x256-20-update.md).
