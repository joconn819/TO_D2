# Stage 2.C.3–2.C.4: 60-update large RAMP continuation and repeat

This extends the 64×32×32 CPU Serial elasticity cantilever from the 20-update RAMP continuation to 60 MMA updates with `change_tolerance=0.01`. It retains the same assembled CG-Jacobi state solve, robust three-field projection at `beta=8`, phase-field weight `0.08`, on-the-fly filter, volume target `0.4`, move limit `0.1`, centered 20% loaded patch, and RAMP schedule from `q=0` to `q=2.4` over the first 12 updates. The final value is held through update 60. One thread was used for Kokkos, deal.II, and OpenMP; each app process ran under the `large_cpu` 8 GiB address-space cap.

## Optimization and resource results

| Output mode | Updates / stop reason | Initial → final ersatz compliance | Volume | Gray fraction | Final max design change | Wall time | Peak RSS | Maximum true linear residual |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Optimization-only, first run | 60 / iteration limit | 1.870715 → 0.246477 | 0.400 | 0.174011 | 0.100 | 2,237.78 s | 419,692,544 B (400.1 MiB) | 9.991e-9 |
| Normal-output repeat | 60 / iteration limit | 1.870715 → 0.246477 | 0.400 | 0.174011 | 0.100 | 2,243.22 s | 419,946,496 B (400.4 MiB) | 9.991e-9 |

The requested 0.01 design-change tolerance was not reached; the design change remained at the 0.1 move limit at the cap. Continuing from 20 to 60 updates at final `q=2.4` changed compliance from `0.248502` to `0.246477` (within the same RAMP material mapping) while gray fraction changed from `0.169189` to `0.174011`. This is neither convergence nor evidence of improved topology quality. Do not compare those RAMP objectives directly with SIMP objectives.

The optimization histories and summary JSONs are byte-identical across output modes. All 121 linear-solve identities, iteration counts, and recomputed residuals match; per-solve timings vary. The normal-output final VTU parses as XML. This repeat provides one high-cost output-mode and run-to-run comparison for task 2.C.4, but does not close its default/high-cost matrix or convergence gate.

## Realized solid and independent response

The normal-output density was thresholded at `0.5` and retained 21,521 density cells plus 724 support/load attachment cells, for 22,245 whole voxels and enclosed volume `0.6788635`. The STL contains 18,256 triangles, is watertight and vertex-manifold, has consistently oriented faces, and matches the retained-cell volume exactly.

Solid-only elasticity reanalysis used 80,856 DoFs and reports compliance `0.10827139`, maximum displacement `3.11738590`, relative free residual `5.066e-11`, and relative vertical force imbalance `1.336e-11`. This response is for the thresholded physical solid, not the RAMP ersatz objective.

## Archive and reproduction

- The optimization-only and normal-output manifests, cases, histories, solve traces, timings, GNU time reports, and final VTU are in [`docs/assets/data/scale-option-probes-c3/ramp-continuation-60/elasticity-3d/`](../docs/assets/data/scale-option-probes-c3/ramp-continuation-60/elasticity-3d/).
- The realization record, binary mask, STL, and solid response are in the sibling [`realization/`](../docs/assets/data/scale-option-probes-c3/ramp-continuation-60/elasticity-3d/realization/) directory.
- Use `cases/c3-ramp-continuation-60-mma-elasticity-3d-convergence.json` with `python3 tools/scale_runner.py run CASE --executable build/repo-serial/topd2 --tier large_cpu --output-cadence optimization_only` for the first-run protocol. The second archived case used the same settings and `--output-cadence normal`.
- The separate realization settings are in `cases/c3-ramp-continuation-60-elasticity-3d-realize.json`.

## Next steps

A controlled 20-update probe halved the MMA move limit from 0.1 to 0.05. Every update in both cases still reached its configured cap, and the smaller cap did not meet the 0.01 change tolerance. This confirms move-cap sensitivity but not optimizer convergence or the cause of persistent updates; see the [move-limit sensitivity report](move-limit-sensitivity-c3.md). A matched CGSSOR run on the same 20-update 64×32×32 RAMP stack reduced mean state iterations by 36% but took 13% longer at similar memory; both solver histories match to roundoff and both remain move-bound at the iteration cap. See the [CGSSOR comparison](ramp-continuation-cgssor-comparison.md). Next compare additional compatible optimizer/material settings and identify a convergence policy before extending fixed-budget runs. Keep the 60-update runs as fixed-budget evidence and retain the current failure to meet tolerance in the roadmap.
