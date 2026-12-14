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

## Penalty and SSOR relaxation sweep

A 90-case iteration sweep tested `γ={0,0.1,0.25,0.5,1,2}` and SSOR `ω={0.8,1.0,1.2,1.4,1.6}` on all three placements. Each row below lists iterations in ascending ω order:

| Placement | γ | 0.8 | 1.0 | 1.2 | 1.4 | 1.6 |
|---|---:|---:|---:|---:|---:|---:|
| p0 | 0 | 153 | 133 | 136 | 146 | 174 |
| p0 | 0.1 | 63 | 54 | 46 | 41 | 42 |
| p0 | 0.25 | 63 | 53 | 45 | 39 | 38 |
| p0 | 0.5 | 63 | 53 | 45 | 38 | 35 |
| p0 | 1 | 65 | 53 | 45 | 39 | 36 |
| p0 | 2 | 68 | 56 | 48 | 43 | 45 |
| p1 | 0 | 92 | 80 | 74 | 72 | 88 |
| p1 | 0.1 | 63 | 53 | 47 | 41 | 42 |
| p1 | 0.25 | 63 | 53 | 46 | 39 | 37 |
| p1 | 0.5 | 64 | 53 | 45 | 38 | 35 |
| p1 | 1 | 65 | 54 | 44 | 39 | 36 |
| p1 | 2 | 68 | 57 | 48 | 44 | 45 |
| p2 | 0 | 122 | 111 | 108 | 109 | 131 |
| p2 | 0.1 | 63 | 53 | 46 | 41 | 41 |
| p2 | 0.25 | 61 | 53 | 45 | 39 | 37 |
| p2 | 0.5 | 63 | 53 | 45 | 39 | 35 |
| p2 | 1 | 65 | 52 | 45 | 39 | 36 |
| p2 | 2 | 68 | 55 | 48 | 44 | 44 |

All 90 sweep solves converged, with no empty cut quadrature; the largest normalized algebraic residual was `3.31e−12`, and maximum affine target L2 deviation was `1.95e−9`. The best shared setting in this grid is `γ=0.5, ω=1.6`, at 35 iterations for each placement. Five repeated solves confirm 35 iterations throughout, with median solve times 2.829, 2.820, and 2.838 ms for p0/p1/p2 and maximum normalized residual `8.65e−13`. The nearby `γ=0.25–1` values are similar, while `γ=2` is worse; therefore this is a bounded tuning result, not a universal parameter choice. The default remains unchanged.

Across all 18 direct/iterative configurations, every solve completed. The maximum iterative algebraic residual normalized by `max(1, ||b||∞)` was `1.79e−12`; direct residuals under the same normalization were below `4.0e−16`. The affine target L2 deviation remained below `2.0e−9`. At this resolution, γ=0.5 cut SSOR iterations by 39–67% and Jacobi iterations by 33–60%; SSOR also had lower iteration counts and solve medians than Jacobi in every matched configuration. The five-run median SSOR solve time was 1.6–3.0× lower with the penalty. These are small fixed-density state solves on this mesh and machine; they do not establish optimization-level or asymptotic performance.

The direct run's factorization time is reported separately from its solve time. The CG timings exclude assembly and preconditioner setup (reported separately) and should not be read as full-process speedups. The penalty changes the operator but preserves the affine manufactured field; direct reference errors remain at the same small scale. No density optimization, ghost-penalty parameter sweep, or SAND KKT preconditioner is covered. The production optimizer remains stopped.

## Reproduction

The archive contains the 18 comparison cases, 90 penalty/SSOR-sweep cases, three nodal fields, initial results, five repeated iterative solves, and cut-fraction checks in [`docs/assets/data/implicit-elasticity-cut-preconditioning/`](../docs/assets/data/implicit-elasticity-cut-preconditioning/).

```sh
python3 tools/topd2.py validate docs/assets/data/implicit-elasticity-cut-preconditioning/cases/p0-g0.5-CGSSOR.json
python3 tools/topd2.py run docs/assets/data/implicit-elasticity-cut-preconditioning/cases/p0-g0.5-CGSSOR.json \
  --executable build/repo-serial/topd2 --backend serial \
  --output-dir /tmp/topd2-elasticity-cut-p0-g05-ssor
```

The serialized app build, case validation, direct references, and fixed-density iterative runs succeeded. No tests or optimizer runs were performed.
