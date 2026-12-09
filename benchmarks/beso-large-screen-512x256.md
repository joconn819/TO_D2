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

## Next

The radius diagnostic above completes an initial fragmentation and objective-stability investigation, but it does not close the BESO quality gate. Broaden C3 coverage only with this filter/runtime tradeoff recorded; any spatial regularization or connectivity-aware ranking needs its own controlled comparison. Tasks 2.D.1–2.D.2 have since added versioned MMA/RAMP restart checkpoints; continue broader C3 coverage before the 2.D.3 mesh ladders.
