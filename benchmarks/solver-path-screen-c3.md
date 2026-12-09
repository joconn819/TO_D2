# Stage 2.C.3: large-grid solver-path screen

This fixed-setting screen checks alternate iterative solver/preconditioner choices against the completed volume-only MMA cases in [`scale-option-probes-c3.md`](scale-option-probes-c3.md). Each successful run uses the same grid, physics model, on-the-fly filter, SIMP `p=3`, fixed robust projection `beta=8`, phase-field term, move limit, four optimizer updates, and volume fraction `0.4` as its baseline. Solver, operator choice where required, and the iteration cap are the only case-level changes. All runs used the `large_cpu` tier's 8 GiB process address-space cap.

## Results

| Physics · grid | Baseline solver | Alternate solver | Alternate cap | Maximum objective-history difference | Average / maximum state iterations, baseline → alternate | Peak RSS, baseline → alternate | Maximum true residual, alternate |
|---|---|---|---:|---:|---:|---:|---:|
| Elasticity · 2D · 512×256 | CGSSOR | CGJacobi | 6,000 | 9.31×10⁻⁸ | 1,188 / 1,490 → 2,816 / 3,204 | 210.5 / 210.3 MiB | 1.06×10⁻⁸ |
| Elasticity · 3D · 64×32×32 | CGJacobi | CGSSOR | 1,500 | 7.61×10⁻⁹ | 498 / 602 → 542 / 553 | 401.4 / 400.1 MiB | 9.64×10⁻⁹ |
| Heat · 2D · 512×256 | CGJacobi | CGSSOR | 3,000 | 1.91×10⁻⁸ | 1,580 / 1,647 → 542 / 553 | 148.3 / 148.0 MiB | 4.92×10⁻⁹ |
| Heat · 3D · 40³ | CGJacobi | unpreconditioned CG | 3,000 | 5.24×10⁻¹⁰ | 83 / 104 → 673 / 1,675 | 123.5 / 122.3 MiB | 9.99×10⁻⁹ |

The reported objective-history differences are maxima over all five recorded entries, including the initial evaluation. All four successful alternate runs ended at volume `0.4`; their gray fractions exactly match their paired baseline histories. Each stopped at the four-update limit. These results show close response agreement for the tested runs, not convergence or a universal solver ranking. CGSSOR reduced the heat 2D iteration count substantially, while adding per-application work. Unpreconditioned 3D heat CG needed a higher cap and substantially more iterations than CGJacobi.

Two first attempts hit their linear-iteration limits before any optimization update: CGJacobi on 2D elasticity at 3,000 iterations (reported residual `3.68e-9`) and unpreconditioned 3D heat CG at 1,500 iterations (`1.28e-9`). Increasing the caps to 6,000 and 3,000, respectively, allowed all four optimizer updates. Both initial failed attempts and the successful retries are archived.

Peak RSS stayed between 122 and 401 MiB. Wall times are recorded in the manifests but are not ranked: the original comparison baselines did not pin thread variables, while some alternate runs explicitly used one thread. Preconditioner setup/apply timings and state solve iteration summaries are preserved for future carefully matched timing work.

## Reproduction and archive

Inputs are [`cases/c3-solver-*.json`](../cases/). Run sequentially with `python3 tools/scale_runner.py run CASE --executable build/repo-serial/topd2 --tier large_cpu --output-cadence optimization_only`, using a unique run ID, output directory, and manifest path. The per-run archive is under [`docs/assets/data/scale-option-probes-c3/solver-comparison/`](../docs/assets/data/scale-option-probes-c3/solver-comparison/); see its [index](../docs/assets/data/scale-option-probes-c3/README.md). Failed attempt logs are retained so the original iteration caps and residuals can be inspected.
