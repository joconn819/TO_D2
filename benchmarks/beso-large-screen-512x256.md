# Stage 2.C.3: BESO large-grid capability screen

This CPU Serial screen exercises the experimental BESO optimizer on the 512×256 2D elasticity cantilever. The paired OC input uses the same mesh, centered 20% load patch, target volume, one-field sensitivity filter, physical filter radius, linear SIMP law, solver, and update budget; only the optimizer and case name differ. The models use optimizer-specific starting designs: OC starts at volume 0.4, while BESO starts fully solid. The results therefore establish capability and resource behavior, not a controlled topology-quality ranking.

## Shared setup and outcomes

Both runs use a 2×1 rectangle with 131,072 design cells and 263,682 elasticity DoFs; assembled CGSSOR; on-the-fly one-field sensitivity filtering with radius `0.01875` (4.8 cell widths); SIMP `p=1`; no regularization; minimum density 0; target volume 0.4; and 35 updates. The central 20% of the free face carries the vertical load. OMP, deal.II, and Kokkos threads were pinned to one, and each process ran under an 8 GiB virtual-address-space limit. The solve tolerance is `5e-9` with a 6,000-iteration cap.

| Optimizer | Initial → final compliance | Initial → final volume | Final gray fraction | Final design change | State iterations, mean (range) | Maximum recomputed residual | App wall time | Peak RSS |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| OC | 3.628904 → 2.457318 | 0.400000 → 0.400000 | 0.731171 | 0.004572 | 1,051.86 (982–1,068) | 5.001e-9 | 357.97 s | 211,902,464 B |
| BESO | 1.453739 → 9.200457 | 1.000000 → 0.399994 | 0.000000 | 0.019989 | 2,175.22 (921–3,945) | 5.109e-9 | 699.45 s | 212,856,832 B |

Each completed 36 state evaluations and stopped at the requested iteration cap. BESO's 52,428 occupied cells match the discrete target (0.399994); its final density field contains only 0/1 values. It retained all 256 clamp cells and all 52 cells in the centered load patch. A four-neighbor cell-connectivity check finds 370 solid components, including 296 components of at most ten cells; the largest component contains 93.34% of the solid cells. The topology is still fragmented, so this is not evidence of an acceptable final design. BESO also remains move-bound at the cap.

The objective histories should not be compared as optimizer rankings: the initial designs differ, and BESO preserves full clamp/load cells while the OC configuration does not impose those passive cells. The OC result is shown as contextual evidence under the same physical mesh and response.

## Filter-radius diagnostic

To diagnose the fragmented topology without changing the load, solver, update budget, or filter-storage implementation, a second 512×256 BESO screen doubled the physical one-field sensitivity-filter radius from `0.01875` (4.8 cell widths) to `0.0375` (9.6 cell widths). Both runs used one CPU thread, on-the-fly filtering, assembled CGSSOR, 35 updates, a `5e-9` requested solve tolerance, a 6,000-iteration cap, and an 8 GiB process address-space limit. The wider-radius case also has an optimization-only execution and a normal-output repeat; their complete history rows match exactly.

| Filter radius | Final compliance | Peak compliance at update 31 | Four-neighbor solid components | Largest component share | Components ≤10 cells | App wall / peak RSS |
|---:|---:|---:|---:|---:|---:|---:|
| 0.01875 | 9.200457 | 9.344017 | 370 | 93.34% | 296 | 699.45 s / 212.86 MB |
| 0.0375 | 14.471487 | 17.720924 | 146 | 95.58% | 107 | 801.25 s / 212.48 MB |

The wider filter reduced the component count by 60.5% and raised the largest-component share by 2.45 percentage points, while reducing the number of components of at most ten cells from 296 to 107. It still leaves 203 cells in those small components and is not a connected-solid result. Final compliance is 57.3% higher than the baseline, and the update-31 peak is nearly twice the baseline final response. Thus doubling the filter radius improves these connectivity indicators at a substantial objective and runtime cost; it does not qualify topology quality. Both final fields retained all 256 clamp cells and all 52 centered-load cells, used 52,428 binary solid cells (volume 0.399994), and passed the 1e-8 true-residual gate; the wider-radius maximum recomputed residual is 5.492e-9.

Objective history is relatively smooth during the volume-removal phase, then becomes unstable during swaps at the target volume. The baseline updates 32–35 alternate compliance between 8.831 and 9.203. With the wider filter, compliance peaks at 17.721 on update 31 and falls to 14.471 by update 35; updates 32–35 are 16.741, 14.720, 14.595, and 14.471. The implementation globally ranks cells and swaps candidates without spatial or connectivity constraints. That mechanism is a plausible cause of the remaining islands and post-target objective changes, but this experiment does not isolate causality. Keep the BESO design-quality gate open; a spatial penalty must be tested against its risk of suppressing legitimate narrow members.

The normal-output repeat, optimization-only run, density preview, exact case, and independently computed cell-component metrics are archived at [`docs/assets/data/scale-option-probes-c3/beso-large-512x256/filter2x/`](../docs/assets/data/scale-option-probes-c3/beso-large-512x256/filter2x/).

## Solver-cap calibration

The first BESO attempt with a 3,000-iteration limit stopped when deal.II's CG estimate reached `1.857e-9` at the cap; app wall time was 476.45 s and peak RSS was 212,860,928 B. A retry with a 6,000 cap and `1e-8` requested tolerance completed, but two recomputed residuals slightly exceeded `1e-8` (maximum `1.006e-8`). The final matched pair uses tolerance `5e-9`; both maximum recomputed residuals pass the required `1e-8` acceptance gate, with the BESO maximum `5.109e-9`. The earlier attempts are preserved under the archive's `attempts/` directory.

## Artifacts and reproduction

- [Archived OC run](../docs/assets/data/scale-option-probes-c3/beso-large-512x256/oc/) and [BESO run](../docs/assets/data/scale-option-probes-c3/beso-large-512x256/beso/): case, manifest, resolved settings, history, solver trace, timing, density VTU, and process logs.
- [BESO cap and tolerance attempts](../docs/assets/data/scale-option-probes-c3/beso-large-512x256/attempts/).
- Inputs: [`cases/c3-beso-large-oc-512x256.json`](../cases/c3-beso-large-oc-512x256.json) and [`cases/c3-beso-large-beso-512x256.json`](../cases/c3-beso-large-beso-512x256.json).

Reproduce either run sequentially with `ulimit -v 8388608`, `OMP_NUM_THREADS=1 DEAL_II_NUM_THREADS=1 KOKKOS_NUM_THREADS=1`, and `python3 tools/scale_runner.py run CASE --executable build/repo-serial/topd2 --run-id RUN_ID --tier large_cpu --output-dir OUTPUT --output-cadence normal --manifest-output MANIFEST`.

## Longer-run and sensitivity-filter correction

A 100-update repeat at the original radius and original plain-averaging sensitivity filter tested whether the 35-update result was simply under-budgeted. The target volume was reached at update 31, leaving 69 updates at binary volume. Instead of improving, the final compliance increased to 10.918161; the four-neighbor component count rose from 370 to 471, and components of at most ten cells rose from 296 to 398 (1,015 cells). The largest component still holds 94.63% of solid cells. All 256 clamp cells and 52 centered-load cells remain, volume is 0.399994, and the maximum recomputed residual is 5.147e-9. The run took 2,940.36 s and peaked at 211,435,520 B RSS. More updates alone do not repair the fragmented design.

The implementation review found that BESO used `filter.apply`, a plain neighborhood average, while the codebase already provides the density-weighted sensitivity operator used by the other gradient optimizers. The BESO sensitivity path now uses `filter.apply_sensitivity` with the same `max(minimum_density, 1e-3)` floor. A matched 35-update run changes only that filtering rule: mesh, initial full-solid design, centered load, volume target, radius, move limit, solver, and stopping budget are unchanged.

| BESO sensitivity treatment | Final compliance | Four-neighbor components | Largest-component share | Components ≤10 cells / cells | Wall / peak RSS | Maximum true residual |
|---|---:|---:|---:|---:|---:|---:|
| Plain average, 35 updates | 9.200457 | 370 | 93.34% | 296 / 797 | 699.45 s / 212.86 MB | 5.109e-9 |
| Plain average, 100 updates | 10.918161 | 471 | 94.63% | 398 / 1,015 | 2,940.36 s / 211.44 MB | 5.147e-9 |
| Density-weighted, 35 updates | 2.767762 | 313 | 99.29% | 312 / 371 | 734.62 s / 211.68 MB | 5.010e-9 |

The density-weighted 35-update run retains all attachment cells, the binary 0.399994 volume, and the residual gate. Its compliance is 69.9% lower than the matched plain-average run, and the largest connected component contains 99.29% of solid cells. The image still contains many thin seams and disconnected fragments; 371 solid cells remain in 312 tiny components. Do not describe this field as an acceptable or converged design.

The [three-design visual comparison](../docs/assets/data/scale-option-probes-c3/beso-large-512x256/beso-comparison-512x256.png) and [objective history](../docs/assets/data/scale-option-probes-c3/beso-large-512x256/objective-history.png) are archived with the [100-update run](../docs/assets/data/scale-option-probes-c3/beso-large-512x256/100-update/) and [density-weighted run](../docs/assets/data/scale-option-probes-c3/beso-large-512x256/weighted-sensitivity/). The complete run bundle includes case, manifest, resolved settings, optimization and solve histories, timing, logs, density VTU, and independently computed connectivity metrics.

## Filter-radius probe with density-weighted sensitivities

The wider-radius experiment was repeated after correcting BESO to use the density-weighted sensitivity filter. This is matched to the radius-0.01875 density-weighted run at the same 35-update budget; only the physical radius doubles to 0.0375 (9.6 cell widths).

| Radius | Final compliance | Four-neighbor components | Largest-component share | Components ≤10 cells / cells | Wall / peak RSS | Maximum true residual |
|---:|---:|---:|---:|---:|---:|---:|
| 0.01875 | 2.767762 | 313 | 99.292% | 312 / 371 | 734.62 s / 211.68 MB | 5.010e-9 |
| 0.0375 | 2.955811 | 200 | 99.334% | 194 / 270 | 697.48 s / 211.17 MB | 5.001e-9 |

Doubling the radius reduces total components by 36.1%, tiny components by 37.8%, and cells in those tiny components by 27.2%; compliance rises 6.8%. Both runs retain all 256 clamp cells and 52 centered-load cells, the 0.399994 binary volume, and the true-residual gate. The largest-component share improves only 0.042 percentage points. This gives a clearer connectivity/runtime tradeoff for the corrected filter, but 200 components remain and the final update is still move-bound. Keep topology qualification open.

![Matched density-weighted BESO designs at filter radii 0.01875 and 0.0375](../docs/assets/data/scale-option-probes-c3/beso-large-512x256/weighted-radius-comparison-512x256.png)

The exact wider-radius case, manifest, history, solve trace, VTU, preview, and topology metrics are archived at [`docs/assets/data/scale-option-probes-c3/beso-large-512x256/weighted-sensitivity-radius2x/`](../docs/assets/data/scale-option-probes-c3/beso-large-512x256/weighted-sensitivity-radius2x/).

## Longer density-weighted run: 80 updates

A matched continuation probe extended the corrected-filter case from 35 to 80 updates with the same mesh, radius, 2% discrete BESO rate, solver, load, and 0.399994 target volume. This tests whether additional fixed-volume swaps repair the poor appearance and connectivity. The case reaches target volume at update 31, so the 80-update result includes 49 swaps at fixed volume.

| Updates | Compliance | Four-neighbor components | Largest-component share | Components ≤10 cells / cells | Volume | Wall / peak RSS | Maximum true residual |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 35 | 2.767762 | 313 | 99.292% | 312 / 371 | 0.399994 | 734.62 s / 211.68 MB | 5.010e-9 |
| 80 | 2.803939 | 320 | 98.859% | 315 / 497 | 0.399994 | 1,698.00 s / 204.66 MB | 5.010e-9 |

More fixed-volume updates do not improve this BESO design: compliance is 1.3% higher, the component count rises by seven, the largest-component share falls, and tiny-component cell count rises by 34%. The density-weighted filter alone and iteration count are insufficient to qualify the topology. Both runs retain all 256 clamp cells, all 52 centered-load cells, exact binary target volume, and the 1e-8 residual gate. The 80-update run remains move-bound at its cap.

![Density-weighted BESO at 35 and 80 updates on the matched 512 by 256 cantilever](../docs/assets/data/scale-option-probes-c3/beso-large-512x256/weighted-35-vs-80-512x256.png)

The [80-update density preview](../docs/assets/data/scale-option-probes-c3/beso-large-512x256/weighted-sensitivity-80-update/density-preview.png), [objective history](../docs/assets/data/scale-option-probes-c3/beso-large-512x256/weighted-objective-history-35-80.png), exact case, manifest, VTU, solver trace, and independently recomputed connectivity metrics are archived in [`weighted-sensitivity-80-update/`](../docs/assets/data/scale-option-probes-c3/beso-large-512x256/weighted-sensitivity-80-update/). Keep classic BESO experimental and unqualified. The separate connected variant now passes the fixed-budget 512×256 volume, attachment, and connectivity gates; see the matched report. Do not generalize this connected result to other loads or dimensions.

## Next

Classic BESO remains unqualified: the corrected-filter radius probe leaves 270 cells in 194 tiny components, and the matched 80-update base-radius run worsens to 315 tiny components containing 497 cells. The separate connected variant passes the 512×256 fixed-budget topology, volume, attachment, and residual screen, but remains experimental until convergence behavior and broader supported problems are checked. Do not generalize the 2D single-load cantilever evidence to 3D or multiple loads. Continue broader compatible C3 coverage before the 2.D.3 mesh ladders.

See the [matched connected BESO screen](beso-connected-512x256.md): it eliminates disconnected fragments with a 0.16% compliance increase at this fixed budget.
