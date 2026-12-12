# 20-update GCMMA/MMA heat filter-storage comparison

This extends the matched 512×256 heat optimizer screen to compare the existing CSR filter storage with the selectable `on_the_fly` implementation. Within each optimizer pair, the mesh, Q1 NAND formulation, physics, centered sink, SIMP p=3, two-field density filter, filter radius, assembled CG-Jacobi solver, 40% volume target, 0.1 move limit, tolerance, and 20-update cap are unchanged. Only filter storage and the case name differ. CPU Serial runs were executed sequentially with one thread and a 4 GiB address-space cap.

## Results

| Optimizer | Storage | Final compliance | Volume | Maximum true residual | Wall time | Peak RSS | Stored filter entries |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| GCMMA | CSR | 11.270965 | 0.400000 | 5.0063e−9 | 216.64 s | 264,744,960 B | 5,843,052 |
| GCMMA | On-the-fly | 11.270965 | 0.400000 | 5.0063e−9 | 219.41 s | 159,678,464 B | 0 |
| MMA | CSR | 9.443152 | 0.400000 | 4.9886e−9 | 30.86 s | 264,736,768 B | 5,843,052 |
| MMA | On-the-fly | 9.443152 | 0.400000 | 4.9886e−9 | 32.26 s | 154,742,784 B | 0 |

For each optimizer, the 21-row optimization-history CSV is byte-identical across storage modes. The 62 GCMMA and 21 MMA state-solve traces also match in all non-timing fields, including iteration counts and recomputed residuals. GCMMA's maximum residual is slightly above its requested 5e−9 solver tolerance but below the 1e−8 large-run gate; MMA stays below its requested tolerance. Both runs for each optimizer stop at the fixed update cap with maximum design change 0.1.

On-the-fly storage lowers measured peak RSS by 39.7% for GCMMA and 41.5% for MMA. The single observed wall times are 1.3% and 4.5% higher, respectively. These are one-run comparisons and do not establish a general timing effect. Both storage choices meet the 48 GiB and 60-minute large-CPU limits by wide margins. This is storage and scale evidence, not optimizer convergence or topology-quality evidence.

The runs used optimization-only output, so they do not contain density VTUs or realization artifacts. Each archive includes its original and resolved case, optimization history, linear-solve trace, timing, GNU time output, and scale manifest:

- [GCMMA on-the-fly archive](../docs/assets/data/gcmma-heat-512x256-20-update-on-the-fly/)
- [MMA on-the-fly archive](../docs/assets/data/mma-heat-512x256-20-update-on-the-fly/)
- [Matched case inputs](../cases/gcmma-heat-512x256-20-update-on-the-fly.json) and [MMA case](../cases/mma-heat-512x256-20-update-on-the-fly.json)
- [Earlier CSR GCMMA/MMA report](gcmma-heat-512x256-20-update.md)

Both manifests identify source commit `173bbf4`. They mark the working tree dirty because the archive directories were created inside the repository while collecting the runs; the pre-existing untracked `results/` directory also remains untouched. The case inputs were committed before execution, and no solver source changed during this comparison.

## Reproduction

Run each case sequentially under the same resource cap:

```sh
ulimit -v 4194304
export OMP_NUM_THREADS=1 DEAL_II_NUM_THREADS=1 KOKKOS_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 tools/scale_runner.py run cases/gcmma-heat-512x256-20-update-on-the-fly.json \
  --executable build/repo-serial/topd2 \
  --run-id gcmma-heat-512x256-20-update-on-the-fly --tier large_cpu \
  --output-dir docs/assets/data/gcmma-heat-512x256-20-update-on-the-fly \
  --output-cadence optimization_only \
  --manifest-output docs/assets/data/gcmma-heat-512x256-20-update-on-the-fly/scale-manifest.json
python3 tools/scale_runner.py run cases/mma-heat-512x256-20-update-on-the-fly.json \
  --executable build/repo-serial/topd2 \
  --run-id mma-heat-512x256-20-update-on-the-fly --tier large_cpu \
  --output-dir docs/assets/data/mma-heat-512x256-20-update-on-the-fly \
  --output-cadence optimization_only \
  --manifest-output docs/assets/data/mma-heat-512x256-20-update-on-the-fly/scale-manifest.json
```
