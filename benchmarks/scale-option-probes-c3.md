# Stage 2.C.3: large option-stack continuation probes

This first bounded probe batch exercises a shared high-cost option stack on the existing large CPU grids, with both filter-storage backends. It is the late-continuation screen for task [2.C.3](https://joconn819.github.io/TO_D2/plan.html#task-2-c-3); it does not close the task or establish convergence.

## Protocol

All eight completed runs used Q1, NAND, CPU Serial, MMA, four optimizer updates, optimization-only output, and an 8 GiB per-process address-space limit. Each run reached the configured final material and projection continuation values on update 3 and then evaluated one final update at those values. The common design stack was robust three-field projection (`beta=1` to `8` over 3 updates, thresholds `0.4/0.5/0.6`), SIMP continuation (`p=1` to `3` over 3 updates), and phase-field regularization (weight `0.08`, length scale two cell widths). Heat cases used thermal compliance with an upper bound on mean temperature over the warm half; both constraint residuals remained nonpositive.

The physical filter radii and grids match the existing large-scale baselines: 512×256 for 2D, 64×32×32 for 3D elasticity, and 40³ for 3D heat. Each CSR run was paired with an otherwise identical `on_the_fly` run. The cases and complete raw artifacts are archived in [`docs/assets/data/scale-option-probes-c3/`](../docs/assets/data/scale-option-probes-c3/).

| Physics / dimension | Grid · optimization DoFs | CSR peak RSS / wall | On-the-fly peak RSS / wall | RSS reduction | Max history difference |
|---|---:|---:|---:|---:|---:|
| Elasticity · 2D | 512×256 · 263,682 | 359 MiB / 107.59 s | 211 MiB / 116.93 s | 41.2% | 0 |
| Elasticity · 3D | 64×32×32 · 212,355 | 701 MiB / 121.17 s | 401 MiB / 156.67 s | 42.7% | 0 |
| Heat · 2D | 512×256 · 131,841 | 465 MiB / 25.85 s | 149 MiB / 39.39 s | 67.9% | 0 |
| Heat · 3D | 40×40×40 · 68,921 | 1,153 MiB / 119.31 s | 126 MiB / 188.74 s | 89.1% | 0 |

All eight runs completed four updates, preserved volume fraction `0.4`, and stopped at the requested iteration limit. Each matched pair produced exactly equal objective, volume, maximum-change, and gray-fraction histories. The heat constraint histories also match exactly: final normalized residuals were `-0.047672` in 2D and `-0.827988` in 3D. On-the-fly traversal reduced memory in every pair, while adding 9–69 seconds in these runs; the result supports a memory/runtime tradeoff, not a universal speed recommendation.

## Interpretation and limits

These are fixed-budget probes, not converged topologies. The objective's material law and projection sharpness change during the run, so the initial and final objective values are evaluated under different physical-density mappings and must not be read as a same-model monotonicity check. The final material exponent and projection beta were reached, but a longer continuation/convergence study and independent final-response checks remain necessary. These runs used optimization-only output; mirrored normal-output runs at these grids have not yet been completed. No optimizer or PDE-solver comparison is implied.

The initial 2D heat input used a mean-temperature upper bound of `7`, which made the MMA subproblem infeasible within its move bounds before an update. That failed case, resolved inputs, GNU time output, and application error log are preserved under `heat-2d-infeasible-bound/`. A screening rerun with bound `1000` completed and ended close to the bound in 2D; the configured bound and residual are explicit in the archived input and summary.

The screening run also exposed a scale-runner validation defect: it rejected the mean-temperature adjoint generated for a heat constraint when the objective was thermal compliance. The trace validator now requires and accepts that adjoint when a mean-temperature inequality is present, while retaining the no-adjoint rule for unconstrained thermal-compliance cases. `python3 -m unittest tests.test_scale_runner -q` passes all 30 tests.

## Reproduction

Use `tools/scale_runner.py run` with the matching `cases/c3-*.json` input, the archived run ID, `--tier large_cpu`, `--output-cadence optimization_only`, and the built `topd2` executable. The exact case, resolved case, history, linear-solve trace, optimization summary, timing, GNU time report, and scale manifest for each run are in the archive. The manifests record the source revision, working-tree state, executable hash, measured wall time and peak RSS, and resolved options. Repeat each run sequentially and preserve the 8 GiB address-space limit until the larger high-cost combinations have established a safe memory envelope.

## Next

Continue task 2.C.3 with matched normal-output probes, default-setting and alternate optimizer/solver/filter combinations, and any compatible SIMP/RAMP variants. Extend to longer updates only after comparing solver residuals, response constraints, grayness, and memory. Task 2.C.4 will repeat selected default and high-cost cases for convergence and cold/repeat timing.
