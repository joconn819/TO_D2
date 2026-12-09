# Stage 2.C.3: 20-update RAMP continuation and realized-solid check

This follow-up extends each large C3 physics/dimension case from four to 20 optimizer updates. It uses volume-only MMA, the same mesh, solver/operator, on-the-fly density filter, robust projection fixed at `beta=8`, phase-field regularization, move limit, and target volume `0.4`. RAMP `q` increases linearly from `0` to `2.4` over the first 12 updates, then stays at `2.4` for eight updates. All four were preflight-validated and run sequentially with one thread and the `large_cpu` 8 GiB address-space cap. They reached the iteration limit; none converged under a design-change tolerance.

## Results

| Physics · grid | Gray fraction: fixed q=2.4, 4 updates → q continuation, 20 updates | Final objective at q=2.4: fixed → continued | Final volume | Peak RSS | Wall time | Maximum true residual |
|---|---:|---:|---:|---:|---:|---:|
| Elasticity · 2D · 512×256 | 0.3047 → 0.0296 | 28.9736 → 3.6780 | 0.400 | 209.5 MiB | 704.90 s | 9.99e-9 |
| Elasticity · 3D · 64×32×32 | 0.2816 → 0.1692 | 0.8091 → 0.2485 | 0.400 | 400.1 MiB | 755.53 s | 9.89e-9 |
| Heat · 2D · 512×256 | 0.2542 → 0.0914 | 9.5187 → 2.3988 | 0.400 | 147.1 MiB | 140.07 s | 5.10e-9 |
| Heat · 3D · 40³ | 0.5500 → 0.2555 | 20.8394 → 4.1621 | 0.400 | 123.3 MiB | 439.91 s | 9.89e-9 |

The four-update and 20-update values in each row share the same final RAMP material mapping (`q=2.4`); the longer run spends 12 updates moving from `q=0` to that value. The longer continuation reduced grayness in every tested case, while the 3D fields still had appreciable gray fractions. These fixed-budget comparisons are not convergence or topology-quality rankings. Final objectives at `q=2.4` are comparable within each row, but should not be compared with SIMP objective values because SIMP and RAMP map density to material properties differently.

## 3D elasticity realization and solid reanalysis

The 64×32×32 elasticity continuation was repeated with normal output. Its objective history, summary, and solve identities match the optimization-only run exactly; solve timings vary. The final VTU is parseable and peak RSS was 400.1 MiB. Threshold realization at `0.5` retained 21,668 density-selected cells plus 684 support/load attachment cells, for 22,352 voxels and enclosed volume `0.68213`. The exported STL is watertight and vertex-manifold, with consistently oriented faces and zero volume mismatch against the voxel mask.

Independent solid-only elasticity reanalysis used 81,588 DoFs. It reported compliance `0.10605`, maximum displacement `3.05416`, relative free residual `5.06e-11`, and relative vertical force imbalance `1.44e-10`. The centered load patch is preserved in the reanalysis case. This solid response is a thresholded-geometry result and is not interchangeable with the RAMP ersatz-material objective.

## Reproduction and archive

The four cases are [`cases/c3-ramp-continuation-20-mma-*.json`](../cases/). Run them sequentially with one thread, `python3 tools/scale_runner.py run CASE --executable build/repo-serial/topd2 --tier large_cpu --output-cadence optimization_only`, and unique output/manifest paths. Complete manifests, histories, solver traces, and summaries are archived under [`docs/assets/data/scale-option-probes-c3/ramp-continuation-20/`](../docs/assets/data/scale-option-probes-c3/ramp-continuation-20/). The 3D elasticity directory also contains the [normal-output VTU and manifest](../docs/assets/data/scale-option-probes-c3/ramp-continuation-20/elasticity-3d/normal-output/scale-manifest.json) and the [STL, realization record, mask, and solid response](../docs/assets/data/scale-option-probes-c3/ramp-continuation-20/elasticity-3d/realization/).
