# Fixed-density cut-elasticity stabilization and preconditioning

## Scope

This experiment adds an optional vector ghost penalty to the sampled fixed-density plane-strain reference and compares CG with Jacobi and SSOR preconditioning. The direct UMFPACK solve remains the reference. For a shared face adjacent to at least one intersected cell, the added term is

`γ (λ + 2μ) h ∫ [∂ₙu] · [∂ₙv] ds`.

It is symmetric, uses `γ=0` or `0.5`, and is assembled with a half weight from each adjacent cell visit. It vanishes for the exact affine field. CG uses a relative stopping target of `1e−12` in the RHS L2 norm; output also records the assembled residual normalized by `max(1, ||b||∞)`, setup and solve times, DoFs, and minimum cut fraction integrated with the nonmatching volume quadrature.

The bounded comparison uses a 65×57 background and three ellipse placements. They have 1,720–1,738 displacement DoFs and minimum cut quadrature fractions `2.64e−7`, `1.68e−5`, and `1.47e−3`. For each placement and penalty, UMFPACK, CG-Jacobi, and CG-SSOR (ω=1.2) were run. The iterative comparison has five repeated solves per configuration for timing; iteration counts are deterministic across repeats.

## Iteration and timing results

| Placement | Minimum cut fraction | Ghost penalty | Jacobi CG iterations | SSOR CG iterations | Jacobi solve median (ms) | SSOR solve median (ms) |
|---|---:|---:|---:|---:|---:|---:|
| p0 | 2.64e−7 | 0 | 392 | 136 | 10.68 | 10.62 |
| p0 | 2.64e−7 | 0.5 | 155 | 45 | 4.29 | 3.57 |
| p1 | 1.68e−5 | 0 | 234 | 74 | 6.44 | 5.74 |
| p1 | 1.68e−5 | 0.5 | 156 | 45 | 4.26 | 3.54 |
| p2 | 1.47e−3 | 0 | 308 | 108 | 8.31 | 8.34 |
| p2 | 1.47e−3 | 0.5 | 155 | 45 | 4.35 | 3.57 |

Across all 18 direct/iterative configurations, every solve completed. The maximum iterative algebraic residual normalized by `max(1, ||b||∞)` was `1.79e−12`; direct residuals under the same normalization were below `4.0e−16`. The affine target L2 deviation remained below `2.0e−9`. At this resolution, γ=0.5 cut SSOR iterations by 39–67% and Jacobi iterations by 33–60%; SSOR also had lower iteration counts and solve medians than Jacobi in every matched configuration. The five-run median SSOR solve time was 1.6–3.0× lower with the penalty. These are small fixed-density state solves on this mesh and machine; they do not establish optimization-level or asymptotic performance.

The direct run's factorization time is reported separately from its solve time. The CG timings exclude assembly and preconditioner setup (reported separately) and should not be read as full-process speedups. The penalty changes the operator but preserves the affine manufactured field; direct reference errors remain at the same small scale. No density optimization, ghost-penalty parameter sweep, or SAND KKT preconditioner is covered. The production optimizer remains stopped.

## Reproduction

The archived `cases/` contain the 18 case files, `levelsets/` contains the three nodal fields, and JSON artifacts retain each initial result, five repeated iterative solves, and cut-fraction checks in [`docs/assets/data/implicit-elasticity-cut-preconditioning/`](../docs/assets/data/implicit-elasticity-cut-preconditioning/).

```sh
python3 tools/topd2.py validate docs/assets/data/implicit-elasticity-cut-preconditioning/cases/p0-g0.5-CGSSOR.json
python3 tools/topd2.py run docs/assets/data/implicit-elasticity-cut-preconditioning/cases/p0-g0.5-CGSSOR.json \
  --executable build/repo-serial/topd2 --backend serial \
  --output-dir /tmp/topd2-elasticity-cut-p0-g05-ssor
```

The serialized app build, case validation, direct references, and fixed-density iterative runs succeeded. No tests or optimizer runs were performed.
