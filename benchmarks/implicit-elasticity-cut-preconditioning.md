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

## Resolution check

The iterative sample limit was raised to 40,000 nodal values; direct UMFPACK cases remain capped at 10,000 nodes, and the model retains its 12,000 displacement-DoF guard. This enabled an additional 129×113 background (14,577 samples) with 6,410–6,412 displacement DoFs. No direct solve was attempted at this resolution.

With SSOR `ω=1.6`, the matched 129×113 comparison is:

| Placement | Minimum cut fraction | DoFs | CG iterations, γ=0 | CG iterations, γ=0.5 | Median solve ms, γ=0 | Median solve ms, γ=0.5 |
|---|---:|---:|---:|---:|---:|---:|
| p0 | 1.11e−6 | 6,412 | 517 | 57 | 117.61 | 13.23 |
| p1 | 4.02e−6 | 6,410 | 818 | 57 | 188.13 | 13.25 |
| p2 | 1.27e−7 | 6,410 | 489 | 57 | 113.38 | 13.14 |

Five repeated solves had identical iteration counts in every row. All runs had no empty cut quadrature; the maximum normalized algebraic residual was `3.54e−12` without the penalty and `1.03e−12` with it. The affine target L2 deviations were `1.44e−10`–`1.49e−10` without the penalty and `4.29e−11`–`4.76e−11` with it. Relative to the 65×57 study, the penalty keeps iteration growth modest on these two grids, while the no-penalty counts increase sharply for some placements. This is a two-resolution fixed-density check, not an asymptotic conditioning claim.

A 72-case 129×113 SSOR tuning grid then varied `γ={0.25,0.375,0.5,0.625,0.75}` and `ω={1.4,1.6,1.8,1.85,1.9,1.95}`. The best shared count is 49 iterations at `γ=0.625` or `0.75`, `ω=1.8`. Five-repeat comparisons show `γ=0.625, ω=1.8` gives 49 iterations at every placement and median solve times of 11.55, 11.37, and 11.37 ms, versus 57 iterations and 13.23, 13.25, and 13.14 ms at the previous `γ=0.5, ω=1.6`. The tuned setting reduces the repeated solve medians by 12.7–14.2%. The nearby `γ=0.5, ω=1.8` setting needs 49–50 iterations; `γ=0.75` also gives 49, so `γ=0.625` is the lower-penalty choice on this plateau. Raising `ω` to 1.85–1.95 worsens iteration counts and solve time. Across the 72 sweep cases and 45 repeats, no cut quadrature is empty and normalized residuals stay below `2.26e−12`. This is a bounded fixed-density tuning result; it does not justify a universal default or a SAND KKT change. The full archive is in [`resolution-129x113/ssor-tuning/`](../docs/assets/data/implicit-elasticity-cut-preconditioning/resolution-129x113/ssor-tuning/).

## 145×129 resolution confirmation

A further fixed-density check uses 145×129 nodes (18,705 samples) and 8,126–8,162 displacement DoFs. It preserves the three ellipse shapes and placements; grid alignment changes the cut fractions. The matched five-repeat comparison is:

| Placement | Minimum cut fraction | DoFs | γ=0, ω=1.8 iterations / median ms | γ=0.5, ω=1.6 iterations / median ms | γ=0.625, ω=1.8 iterations / median ms |
|---|---:|---:|---:|---:|---:|
| p0 | 5.15e−5 | 8,160 | 1,374 / 377.79 | 63 / 17.48 | 52 / 14.42 |
| p1 | 9.85e−6 | 8,126 | 485 / 132.24 | 63 / 17.36 | 52 / 14.73 |
| p2 | 9.87e−4 | 8,162 | 816 / 225.40 | 63 / 17.38 | 52 / 14.41 |

The tuned setting again wins at every placement: compared with the prior setting it removes 11 iterations and lowers median solve time by 15–17%. Without ghost penalty, CG takes 485–1,374 iterations. All 45 runs reproduce their iteration counts, have nonempty cut quadrature, and keep the normalized algebraic residual below `1.30e−11`; maximum affine target L2 error is `4.84e−10`. The smallest cut fraction here is `9.85e−6`, larger than the `1.27e−7` cut represented at 129×113, so this confirms a finer grid but does not repeat the worst cut placement. At 18,705 samples the direct-solver case cap prevents an UMFPACK reference; the existing 12,000-DoF model guard is respected. These remain fixed-density state solves, not optimization or SAND KKT results. Replay inputs and repeats are archived in [`resolution-145x129/`](../docs/assets/data/implicit-elasticity-cut-preconditioning/resolution-145x129/).

## 169×151 severe-cut confirmation and solver controls

A 169×151 follow-up reaches 11,022–11,040 displacement DoFs, below the model cap. Five repeated solves give:

| Placement | Minimum cut fraction | DoFs | γ=0, ω=1.8 iterations / median ms | γ=0.5, ω=1.6 iterations / median ms | γ=0.625, ω=1.8 iterations / median ms |
|---|---:|---:|---:|---:|---:|
| p0 | 7.45e−5 | 11,026 | 595 / 205.28 | 71 / 25.06 | 56 / 20.09 |
| p1 | 2.69e−8 | 11,040 | 4,226 / 1,470.30 | 71 / 25.20 | 56 / 19.74 |
| p2 | 4.74e−6 | 11,022 | 755 / 261.66 | 71 / 24.81 | 56 / 19.74 |

The tuned setting remains 56 iterations across placements, including the p1 cut fraction `2.69e−8`; the no-penalty solve takes 4,226 iterations there. All 45 repeated runs reproduce their counts, with no empty cut quadrature and maximum normalized algebraic residual `3.63e−12`. A 36-case local sweep across `γ={0.5,0.625,0.75}` and `ω={1.6,1.7,1.8,1.85}` retains the shared minimum at `γ=0.625, ω=1.8`; p1 ties at `ω=1.85`, but p0 and p2 are faster at 1.8.

This increment also fixes the sampled elasticity case path to honor `solver_options.maximum_iterations` and `solver_options.relative_tolerance`; previously, the model hard-coded a DoF-scaled limit and `1e−12` tolerance. All archived iterative cases now explicitly request 10,000 iterations and `1e−12`, preserving the measured solve controls. Representative replay after the change reproduces p1’s 4,226 iterations and p0’s tuned 56 iterations. The direct-solver node cap still prevents a UMFPACK reference at this resolution. These fixed-density state solves do not change or qualify the SAND KKT preconditioner. Cases, level sets, repeats, and tuning records are in [`resolution-169x151/`](../docs/assets/data/implicit-elasticity-cut-preconditioning/resolution-169x151/).

## 173×153 near-cap confirmation

The next 26,469-sample grid reaches 11,424–11,440 displacement DoFs, leaving 560 DoFs below the model guard. Its minimum cut fraction is `6.79e−7`; the 169×151 p1 case remains the more severe cut at `2.69e−8`. Five-repeat results are:

| Placement | Minimum cut fraction | DoFs | γ=0, ω=1.8 iterations / median ms | γ=0.5, ω=1.6 iterations / median ms | γ=0.625, ω=1.8 iterations / median ms |
|---|---:|---:|---:|---:|---:|
| p0 | 6.76e−6 | 11,440 | 693 / 248.98 | 72 / 26.09 | 57 / 20.58 |
| p1 | 4.17e−6 | 11,436 | 1,189 / 425.49 | 72 / 26.31 | 57 / 20.69 |
| p2 | 6.79e−7 | 11,424 | 1,035 / 370.47 | 72 / 26.28 | 58 / 21.28 |

The tuned setting removes 14–15 iterations and improves median solve time by 19.0–21.4% over the previous setting. All 45 runs reproduce their counts, no cut quadrature is empty, and the maximum normalized residual is `4.98e−12`. The iterative case controls are explicitly `maximum_iterations=10000` and `relative_tolerance=1e−12`. Cases and measurements are archived in [`resolution-173x153/`](../docs/assets/data/implicit-elasticity-cut-preconditioning/resolution-173x153/).

At the same severe p1 cut, four affine strain modes check how CG iteration counts change with the right-hand side while the stiffness matrix stays fixed:

| Affine mode | γ=0 iterations | γ=0.5, ω=1.6 iterations / median ms | γ=0.625, ω=1.8 iterations / median ms |
|---|---:|---:|---:|
| x extension | 3,637 | 71 / 24.75 | 57 / 19.83 |
| y compression | 3,547 | 69 / 24.06 | 57 / 20.57 |
| symmetric shear | 4,452 | 71 / 24.58 | 57 / 20.25 |
| mixed strain | 3,793 | 71 / 24.72 | 57 / 20.15 |

Five repeats reproduce the stabilized counts. The tuned setting lowers solve medians by 14.5–19.9% over the previous setting across the four right-hand-sides. No cut quadrature is empty and the maximum residual in stabilized repeats is `1.61e−12`. The no-penalty result is one solve per mode; its maximum residual is `8.92e−12`. This extends the measured RHS scope for the fixed-density state solver, but it is not geometry-independent or optimization-level qualification. Inputs and records are in [`resolution-169x151/load-orientation-check/`](../docs/assets/data/implicit-elasticity-cut-preconditioning/resolution-169x151/load-orientation-check/).

Across all 18 direct/iterative configurations, every solve completed. The maximum iterative algebraic residual normalized by `max(1, ||b||∞)` was `1.79e−12`; direct residuals under the same normalization were below `4.0e−16`. The affine target L2 deviation remained below `2.0e−9`. At this resolution, γ=0.5 cut SSOR iterations by 39–67% and Jacobi iterations by 33–60%; SSOR also had lower iteration counts and solve medians than Jacobi in every matched configuration. The five-run median SSOR solve time was 1.6–3.0× lower with the penalty. These are small fixed-density state solves on this mesh and machine; they do not establish optimization-level or asymptotic performance.

The direct run's factorization time is reported separately from its solve time. The CG timings exclude assembly and preconditioner setup (reported separately) and should not be read as full-process speedups. The penalty changes the operator but preserves the affine manufactured field; direct reference errors remain at the same small scale. No density optimization or SAND KKT preconditioner is covered. The penalty and SSOR sweeps apply only to these fixed-density sampled state solves. The production optimizer remains stopped.

## Reproduction

The archive contains the 18 comparison cases, 90 penalty/SSOR-sweep cases, 129×113 iterative cases, a 72-case SSOR tuning grid, 145×129, 169×151, and 173×153 resolution confirmations, repeated solver-option-controlled records, and local tuning data, initial results, and cut-fraction checks in [`docs/assets/data/implicit-elasticity-cut-preconditioning/`](../docs/assets/data/implicit-elasticity-cut-preconditioning/).

```sh
python3 tools/topd2.py validate docs/assets/data/implicit-elasticity-cut-preconditioning/cases/p0-g0.5-CGSSOR.json
python3 tools/topd2.py run docs/assets/data/implicit-elasticity-cut-preconditioning/cases/p0-g0.5-CGSSOR.json \
  --executable build/repo-serial/topd2 --backend serial \
  --output-dir /tmp/topd2-elasticity-cut-p0-g05-ssor
python3 tools/topd2.py validate docs/assets/data/implicit-elasticity-cut-preconditioning/resolution-129x113/ssor-tuning/cases/p0-g0.625-w1.8.json
```

The serialized app build and all archived case validations succeeded; direct references were limited to grids within the 10,000-node cap, and fixed-density iterative runs succeeded. No tests or optimizer runs were performed.
