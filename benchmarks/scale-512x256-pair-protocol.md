# 512×256 assembled / native MatrixFree comparison protocol

This freezes the matched inputs for roadmap task [2.A.2](https://joconn819.github.io/TO_D2/plan.html#task-2-a-2). It does not claim a performance or numerical comparison; that requires the bounded runs in task 2.A.3.

## Frozen pair

| Setting | Assembled | Native MatrixFree |
|---|---|---|
| Case | [`elasticity-cantilever-512x256-assembled-ssor-matched-probe.json`](../cases/elasticity-cantilever-512x256-assembled-ssor-matched-probe.json) | [`elasticity-cantilever-512x256-matrixfree-mg-matched-probe.json`](../cases/elasticity-cantilever-512x256-matrixfree-mg-matched-probe.json) |
| Physics / formulation / optimizer | elasticity / NAND / OC | same |
| Mesh / load | generated 512×256, 2×1; centered 20% right-face patch | same |
| Filter / target / move limit | radius 0.01875; volume 0.4; move 0.1 | same |
| Outer updates | 2 | 2 |
| Linear tolerance / iteration cap | 1e-8 / 3000 | 1e-8 / 3000 |
| Output cadence | normal; final density and per-update histories | same |
| Backend / threads | Serial / one thread | Serial / one thread |
| Operator | assembled | native `matrix_free_cpu` |
| Solver / preconditioner | CGSSOR / SSOR | CGMG / geometric multigrid |

Run each separately with `OMP_NUM_THREADS=1 DEAL_II_NUM_THREADS=1 KOKKOS_NUM_THREADS=1` and `tools/scale_runner.py run`, using unique output directories and run IDs. Record resolved cases, peak RSS, wall time, optimization DOFs, filter neighbor counts (if available), linear solve traces, and stop reasons. Do not run concurrently. The pair intentionally compares each operator’s supported preconditioner, so the result is an end-to-end solver-path comparison, not an isolated operator-only benchmark. Both outputs are normal cadence so final density exports and histories are comparable.

## Acceptance for the probe

Before any longer run, both probes must finish two outer updates, write schema-current manifests and expected artifacts, retain the requested solver/operator identity in the resolved case, and record residual/iteration traces and resource use. Compare objectives and volumes at each common update; compare density fields by physical cell location after confirming output ordering. If either path fails convergence or exceeds the scale gate, preserve its failure record and stop before the 20-update pair. The native MatrixFree path is subject to the user’s low-memory constraint; run it only after the assembled probe completes and is reviewed.
