# Optimization phase timings · 2D smoke cases

Roadmap task [2.B.2](https://joconn819.github.io/TO_D2/plan.html#task-2-b-2) adds application timing schema v2 and reports nested model phases in the scale manifest. The checks use a 12×8 heat case for three updates and an 8×4 projected elasticity case for four updates. Each was run once with CPU Serial and once with the CUDA-enabled Kokkos backend. All four manifests record source commit `38cfed689258071d8790d718741f18717571d5f9` with a clean working tree.

## Measured phases

| Physics / backend | Model setup (ms) | Projection correction (ms) | Full design evaluations (ms) | Optimizer updates (ms) | Outer loop (ms) | Process (s) | Peak RSS (MiB) |
|---|---:|---:|---:|---:|---:|---:|---:|
| Heat · CPU Serial | 0.102 | 0 | 3.119 | 0.399 | 1.924 | 0.18 | 62.38 |
| Heat · CUDA | 0.327 | 0 | 5.721 | 3.899 | 7.752 | 0.58 | 278.75 |
| Elasticity · CPU Serial | 0.057 | 0.593 | 9.767 | 0.259 | 8.046 | 0.19 | 63.90 |
| Elasticity · CUDA | 0.298 | 13.314 | 10.962 | 5.447 | 23.895 | 0.60 | 276.88 |

The CUDA backend runs Kokkos design-field operations; deal.II finite-element setup and PDE solves remain on the CPU. These single, very small runs only verify timing capture and manifest validation. Their timings include process and synchronization overhead and are not CPU/GPU performance comparisons. The projected elasticity case stopped at its four-update cap; its compliance rose from 178.3373 to 619.3159, so it is not evidence of optimization convergence.

## Scope and nesting

- **Model setup** measures model-owned design arrays, filter, optimizer state, and initial mapping before the first design evaluation. It excludes finite-element setup performed for each evaluation.
- **Projection volume correction** is the synchronized sum of every correction call, including initial-design correction and loop updates. It is zero when projection is disabled and can overlap model setup or the outer loop.
- **Full design evaluations** sums each evaluation of a design, including finite-element setup, state and adjoint solves, and objective sensitivity assembly. It includes the initial design and overlaps the outer loop.
- **Optimizer updates** is synchronized time inside the optimizer update routine only; it is nested within the outer-loop timer.
- **Outer loop** remains the wall time around the full iteration loop, including physics solves, sensitivities, design mapping, updates, and history collection.

Nested counters are attribution measurements and must not be added together as disjoint wall-clock phases. Schema v1 timing files remain readable; their new measurements stay explicitly unavailable. The scale manifest validates finite nonnegative values and checks each phase against the parent interval its scope permits.

## Reproduction files

- [Heat input case](../cases/heat-volume-to-sink-geometry-2d.json) and [projected elasticity input case](../cases/projection-elasticity-2d.json)
- [CPU and CUDA manifests, timing files, histories, and output artifacts](../docs/assets/data/optimization-phase-timing-2d/)
- [Timing parser and manifest checks](../tools/scale_runner.py)
