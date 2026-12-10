# Academic benchmark coverage crosswalk

This inventory separates runnable integration cases from academic benchmark evidence. A case is counted as a literature reproduction only when its domain, boundary/load data, material law, filter, objective, constraints, discretization, and comparison protocol match a cited source. Otherwise label it an adaptation or internal verification case. The repository's 28-case CPU/CUDA matrix is option-parity evidence; it does not satisfy the 16-problem academic suite.

## Base case coverage

| Planned case | Current input or evidence | Current classification | Main gap before counting it |
|---|---|---|---|
| 2D elasticity: end-loaded cantilever | `cases/mvp-cantilever-solid.json`, `cases/elasticity-single-load-cantilever-reference-2d.json`; centered-load and large-grid variants | Internal fixture / literature-inspired; centered patch differs from common point or full-edge loading | Freeze one reference setup and compare response, optimized field, and mesh convergence against it |
| 2D elasticity: half MBB | `cases/mbb-reference.json`, `cases/mbb-reference-120x40.json`, `cases/mbb-optimized-q1-60x20.json`, `cases/mbb-optimized-q2-60x20.json`, and `cases/mbb-realized-q1-design-q2-solid-60x20.json`, `cases/mbb-realized-q1-design-q1-refined-solid-60x20.json`, and `cases/mbb-realized-q1-design-q2-refined-solid-60x20.json`; `benchmarks/top88_reference.py` | Q1 Top88 comparison at two resolutions; optimized same-design-grid Q1/Q2 pair reaches the 0.01 change stop; one Q1-designed thresholded solid has matched Q1/Q2 plane-stress responses on the same 606-cell mask | Deeper realized-solid refinement and an independent Q2 reference remain open |
| 2D elasticity: full MBB | `cases/mbb-full-center-load-adaptation-smoke.json`; [setup and verification](mbb-full-adaptation.md) | Candidate full-domain adaptation; small Serial equilibrium checks and one-update runner smoke pass | Freeze a published convention and compare independently; add refined, converged, and realization evidence before academic qualification |
| 2D elasticity: L-bracket | No case found | Missing | Add re-entrant geometry, support/load tags, and a frozen reference; assess stress singularity if stress responses are used |
| 2D elasticity: bridge deck | No case found | Missing | Select a published deck model, domain/passive regions, load and supports; keep it distinct from the 3D bridge slab |
| 2D elasticity: two-load cantilever | `cases/elasticity-two-load-cantilever-2d.json`; [independent fixed-density reference](multiload-cantilever-reference-2d.md) | Literature-inspired adaptation; initial per-load and weighted-compliance values match an independent Q1 plane-strain oracle; CPU/CUDA case checks pass | Reference the optimized density field and refine the load patches/mesh before academic qualification; not a reproduction |
| 2D elasticity: displacement-constrained cantilever | No mechanical displacement-constraint case found | Missing | Implement a differentiable displacement response constraint and validate its adjoint/reference before optimization |
| 3D elasticity: prismatic cantilever | `cases/elasticity-cantilever-16x16x32.json`, refined and large-grid cases | Internal scale/reference fixture; not yet independently matched to a paper | Freeze a literature setup and compare Q1/Q2, mesh, response and realized-solid results |
| 3D elasticity: bridge slab | No bridge-slab case found | Missing | Implement published bridge geometry, passive deck/slab, supports, and distributed load; keep the quarter/symmetry convention explicit |
| 2D heat: square with narrow edge sink | `cases/heat-uniform-square-center-sink.json` and fixed-density Q1/Q2 cases in `cases/heat-hp-*.json`; six direct solves at three equal-DoF pairs | Inspired Dirker–Meyer adaptation, explicitly not a reproduction; full-density PDE ladder archived with residual and resource traces | Add an independent optimized-design reference and continue beyond the finest h/p rung |
| 2D heat: two-sink square | No two-sink optimization case found | Missing | Add multiple sink boundaries with an explicit temperature/flux convention and independent reference |
| 2D heat: localized hot spots | `cases/heat-source-region-2d-realization.json`, `cases/heat-two-source-cases-2d.json` | Internal source-region and multi-case integration fixtures | Freeze a published source/sink arrangement and compare independent responses/topology |
| 2D heat: L-shaped conductor | No L-shaped thermal-domain case found | Missing | Add nonrectangular domain/boundary regions, then compare to a cited L-domain thermal case |
| 2D heat: mean-temperature objective/upper bound | `cases/heat-mean-temperature-constraint-2d.json` and related examples | Implemented response integration; not an academic reference case | Publish the exact named region, target, units/scaling, and independent response/gradient comparisons |
| 3D heat: cube with localized sink | `cases/heat-local-sink-3d-realization.json`, `cases/heat-source-region-3d-realization.json` | Internal integration/realization cases | Add a published localized-sink setup and independent optimized-field response |
| 3D heat: cube with cooled face | `cases/heat-volume-to-sink-3d-realization.json`, 40³ scale cases | Internal volume-to-sink case; balance/reanalysis checks exist | Match the published domain, cooled-face condition, source, material law, and optimization settings |

The source list in the plan includes the [Top88 88-line MBB reference](https://userweb.fct.unl.pt/~pgc/tame/Artigo88code.pdf), a [3D bridge-slab study by Zegard and Paulino](https://paulino.scholar.princeton.edu/sites/g/files/toruqf6546/files/documents/SMO_16_BridgingTopologyOptimization_0.pdf), and a [published 3D heat volume-to-surface problem](https://doi.org/10.1016/j.ijheatmasstransfer.2013.08.015). These are candidate source definitions; no absent case is represented here as implemented or reproduced. The [Dirker–Meyer-inspired square heat case](https://doi.org/10.1115/1.4024615) remains explicitly an adaptation, and its independent fixed-field comparisons do not validate an optimized academic benchmark.

## Additional formulation and mesh variants

| Planned variant | Current evidence | Status |
|---|---|---|
| Circular cutout in a loaded plate | No case found | Missing nonrectangular elasticity domain and benchmark definition |
| Curved thermal domain | No case found | Missing nonrectangular heat domain and benchmark definition |
| Evolving interface, both physics | No evolving sharp-interface optimizer found | Future method and shape-derivative work |
| Matched NAND/SAND runs | NAND cases are established; no qualified SAND optimization run found | SAND implementation and matched solver/optimizer evidence remain open |
| CPU/GPU repeats | Multiple small CPU/CUDA design-kernel parity matrices exist | Integration coverage only; each academic case still needs its own declared CPU/GPU support and parity evidence |
| Uniform h and Q1/Q2 ladders | Seven fixed-density half-MBB elasticity and six fixed-density square-heat adaptation CPU Serial direct solves; each has three equal-DoF pairs and residual/resource traces; matched optimized half-MBB Q1/Q2 pair on one 60×20 design grid; Q1/Q2 solid comparison on the same thresholded mask | Initial 2D analysis ladders and a Q1/Q2 realized-solid comparison at 60×20 and 120×40 are archived. Finest successive heat responses change 1.40% (Q1) and 0.89% (Q2); deeper realized-design and 3D ladders remain open |

## Next work

1. Treat the already matched half-MBB, current heat adaptation, and two-load cantilever adaptation as seed cases. Store each frozen numerical specification alongside its input and reference outputs, with a clear reproduction/adaptation/internal label.
2. Continue Stage 2 task 2.D.3: extend the realized half-MBB response ladder beyond 120×40 and add an independent Q2 reference. Extend representative elasticity and heat cases to 3D with matched physical geometry, recording analysis DoFs, responses, solver work, residuals, and run resources.
3. Add the missing geometry and response capabilities in dependency order: full MBB and L-bracket/domain support; displacement-response constraints; bridge and two-sink cases; then independent reference implementations and larger converged runs.
4. Do not count the 28-case integration matrix or fixed-budget C3 screens toward the 16 academic cases. Update this table only when a case has a runnable input, frozen source definition, archived run, and stated comparison tolerance.
