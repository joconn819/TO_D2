# Density-weighted BESO multi-start follow-up · 128×64

## Scope

This follow-up extends the three connected random starts from the [55-update screen](beso-connected-random-multistart-128x64.md) to a 300-update budget and enables a five-update exact-design stability window. The density-weighted sensitivity filter remains selected for all runs. Mesh, centered 20%-height force patch, 40% target volume, 0.15 m filter radius, linear SIMP, one-field mapping, 0.5 realization threshold, and seeds 17, 29, and 41 remain unchanged.

## Results

| Seed | Stop | Best visited update | Final design objective | Solid compliance | Perimeter / solid cell | p90 width | Components | Boundary loops |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 17 | 300-update cap | 129 | 2.94966 | 2.96233 | 0.2125 | 21 cells | 1 | 3 |
| 29 | 300-update cap | 192 | 2.95657 | 2.97058 | 0.2149 | 21 cells | 1 | 5 |
| 41 | 300-update cap | 80 | 2.95005 | 2.96409 | 0.2106 | 21 cells | 1 | 3 |

All solids retain 3,276 cells (0.399902 volume fraction), preserve clamp and load attachments without added cells, and export watertight STLs. Independent solid free residuals are 3.8–4.2e−10 and force imbalance is below 1.1e−10. The optimizer restored its lowest-objective visited exact-volume state for each run. None reached the stability window: all stopped at the iteration cap and remain move-bound. The p90 width proxy did not improve from the 55-update screen. The three final layouts are visually similar, which is encouraging for these seeds, but three runs do not establish general initialization robustness or mesh independence.

![Three density-weighted BESO seed layouts after up to 300 updates](../docs/assets/data/beso-multistart-128x64-300/density-weighted-multistart.png)

Each CPU Serial run took about 60.5 s in the optimization loop, with 127,856–128,584 KiB peak RSS. Runs were sequential under an 8 GiB virtual-memory cap. These measurements do not include GPU PDE execution; the finite-element solves remain host-side.

## Reproduction and limits

Use `cases/beso-connected-random-128x64-seed{17,29,41}-300.json` with `build/repo-serial/topd2`. Raw histories, resolved cases, run timing, realized meshes, and solid reanalysis are in [`docs/assets/data/beso-multistart-128x64-300/`](../docs/assets/data/beso-multistart-128x64-300/).

This follow-up improves the realized compliance modestly over the 55-update starts while preserving the density-weighted filtered appearance. It does not pass convergence: the five-update stability window was not met, p90 width remains 21 cells, and no independent mesh-refinement comparison has been run. Keep BESO experimental and the density-weighted filter selected.
