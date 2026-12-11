# Density-weighted BESO multi-start screen · 128×64

## Purpose and selected filter

This exploratory screen checks how `BESO_CONNECTED` responds to seeded connected initial designs. **All runs use the density-weighted sensitivity filter**, the selected filtered setup. The unfiltered variant is a known degraded visual comparison and is not used here. The three random starts use the same 128×64 Q1 plane-strain cantilever, centered 20%-height load, 40% target volume, linear SIMP, 0.15 m filter radius, 55-update budget, and 0.5 density threshold. A full-solid start is included as context; it begins at full volume, so only its final realized volume is directly matched to the random-start results.

## Equal-volume realized solids

| Start | Seed | Cells | Solid compliance | Perimeter / solid cell | p90 width (cells) | Components | STL |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| Full solid (context) | — | 3,276 | 3.09443 | 0.29792 | 21.0 | 1 | watertight |
| Connected random | 17 | 3,276 | 2.98618 | 0.21184 | 21.0 | 1 | watertight |
| Connected random | 29 | 3,276 | 2.99075 | 0.20818 | 21.0 | 1 | watertight |
| Connected random | 41 | 3,276 | 2.97083 | 0.21245 | 21.0 | 1 | watertight |

![Four density-weighted BESO starting designs and their realized results](../docs/assets/data/beso-multistart-128x64/density-weighted-multistart.png)

The random-start solids have 3.3–4.0% lower compliance than the full-start context and lower perimeter at the same retained cell count. The three random seeds are not ranked as a reliable winner: all stopped at the fixed 55-update cap, the p90 width proxy remains 21 cells, and their boundary loop counts vary from three to five. This is evidence of initial-condition sensitivity under a fixed budget, not a convergence or topology-quality pass.

## Backend check and memory

Seed 17 was repeated using the CUDA-selected Kokkos design backend. Its design history and STL match the Serial run; the finite-element solves remain host-side. The CPU seed runs took approximately 12 seconds each at about 128 MiB peak RSS. The CUDA-selected run took about 13 seconds at about 303 MiB peak host RSS. All executions were sequential with one thread and an 8 GiB virtual-memory cap.

## Reproduction

The case JSONs under `cases/` select `beso_initialization: connected_random` and seeds 17, 29, and 41. Use `tools/topd2.py run` with `build/repo-serial/topd2` for Serial or `build/repo-cuda-host/topd2` for CUDA. The case records, CPU outputs, solid reanalysis, and the CUDA seed-17 parity record are archived in [`docs/assets/data/beso-multistart-128x64/`](../docs/assets/data/beso-multistart-128x64/). The full-start reference is archived with the [128×64 Woodbury validation](beso-woodbury-128x64.md).

## Next gate

Keep the density-weighted filter as the visual reference. Next, increase the iteration budget and establish convergence and mesh-refinement checks across more seeds before treating these differences as optimizer quality. Retain the predeclared realization gates for exact volume, attachment, connectivity, islands, member width, watertightness, and independent solid response.
