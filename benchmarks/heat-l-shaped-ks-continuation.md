# L-shaped heat KS cap continuation

**Status:** feasibility, backend parity, and independent frozen-design response/gradient evidence for an internal adaptation; optimizer convergence, KKT, refined reoptimization, and literature-reproduction gates remain open. See the [independent reference report](heat-l-shaped-ks-reference.md).

## Problem and settings

The case uses the imported 32×32 L-shaped Q1 mesh: 768 active design cells and 833 temperature DoFs. It has zero volumetric source, a 100 W/m² inward flux on the lower-right 0.5 m boundary, a top-left zero-temperature sink, and insulation elsewhere. The optimizer minimizes thermal compliance with a 30% volume target, a 0.05 m two-field density filter, SIMP p=3, and a 0.05 move limit. The state and adjoint use assembled sparse direct solves.

The source description does not uniquely define a temperature-evaluation region or its dimensions. This experiment labels the normalized central bounds [0.25,0.75]² as an **internal adaptation** and uses the quadrature-sampled KS response with parameter ρ=2. The KS quantity bounds only the included quadrature samples in this region; it is not a bound on the continuous temperature field.

## Continuation method

A 40-update MMA run with a loose 1,000,000 K cap produced a baseline sampled response of

\[
R_0 = 300.833847156\ \mathrm{K}.
\]

Each following run used a cap fraction of R₀ and started from the preceding run's **raw optimizer design vector**. It did not restore MMA multipliers or asymptotes, so this is a design warm start rather than a full optimizer-state restart. Each stage was limited to 40 updates. A stage advanced only when its final normalized KS residual was no greater than 0.002 and its volume error was no greater than 0.002.

Twenty successful stages used caps from 1.05R₀ down to 0.91R₀. The final successful stage reports 273.758801 K, volume fraction 0.299991510, and normalized response residual −5.86e−15. The maximum volume error over successful stages is below 1.0e−5. Every stage stopped at the 40-update limit, so these results do not establish optimizer convergence or KKT satisfaction.

The finer sequence was necessary. A direct 0.99R₀ → 0.97R₀ step failed with `constrained MMA inequality is infeasible within move bounds`. The 0.97R₀ cap succeeded after reaching it through 0.975R₀. From the 0.91R₀ design, a direct 0.90R₀ step again failed move-bound feasibility; a 0.905R₀ step failed the dual feasibility/complementarity gate. Thus 0.91R₀ is the tightest cap demonstrated here.

The raw inputs and stage outputs are archived in [`docs/assets/data/heat-l-shaped-ks-continuation/`](../docs/assets/data/heat-l-shaped-ks-continuation/). [`manifest.json`](../docs/assets/data/heat-l-shaped-ks-continuation/manifest.json) records every successful stage, the failed probes, and the matched backend metrics. Each successful raw design is retained so the continuation chain can be audited. The failed cap probes are documented separately from completed runs.

## CPU and CUDA design-backend comparison

The final 0.91R₀ stage was repeated from the same preceding raw design on the CUDA design backend using an NVIDIA GeForce RTX 4060 Laptop GPU (8,188 MiB reported VRAM). The deal.II state and adjoint solves remained CPU-side. Across the 41-row histories, maximum absolute differences were:

- Objective: 9.50e−10.
- Volume fraction: 1.34e−15.
- Maximum design change: 2.09e−9.
- Final raw design: 1.12e−9 across 768 values.

The maximum relative true state/adjoint linear-solve residual was 8.57e−14 for Serial and 7.83e−14 for CUDA-design execution. Both runs reached the same 40-update cap and response constraint.

Focused heat optimizer tests pass on both Serial and CUDA backends in 2D and 3D. The case-config suite (161 tests) also passes, including imported-Gmsh mesh identity checks for raw-design warm starts.

## Reproduction

The archived cases are in `docs/assets/data/heat-l-shaped-ks-continuation/cases/`. From the repository root, replay a stage with the built executable and choose an output directory outside the archive, for example:

```sh
python3 tools/topd2.py run \
  docs/assets/data/heat-l-shaped-ks-continuation/cases/stage-20.json \
  --executable build/repo-cuda-nvcc-regression-final/topd2 \
  --output-dir build/case-runs/heat-l-shaped-ks-continuation/replay/stage-20 \
  --no-realization --density-output none
```

Run prior stages in order first because each stage references the preceding archived raw design. The same stage-20 input can be replayed with `--backend cuda` and a separate output directory. Set the CUDA, deal.II, and Kokkos runtime library paths when the executable's shared libraries are not on the system loader path.

## Remaining work

1. Justify the region and cap from a fully specified source problem, or keep this case clearly labeled as an internal adaptation.
2. Expose or compute the optimizer KKT diagnostics needed to distinguish a feasible iterate from a converged constrained optimum.
3. Reoptimize after refinement and establish mesh-independent design quality. A frozen physical-density transfer has now been independently solved on 32², 64², and 128² meshes; sampled maximum changes shrink to 0.137% on the last rung. The coarse Q1 response and all 768 conductivity sensitivities match the independent reference. The transferred-field study does not establish optimizer stationarity or a mesh-converged topology.
4. Continue to stricter caps only after resolving the move-bound and dual-feasibility failures. Do not describe the 0.91R₀ result as converged or as a reproduction.
