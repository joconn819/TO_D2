# Stage 2.C.3: large-grid SIMP/RAMP material-law screen

This four-case RAMP screen pairs with the fixed-setting SIMP MMA cases in [`scale-option-probes-c3.md`](scale-option-probes-c3.md). Each run uses the same grid, physics, MMA optimizer, solver/operator, on-the-fly filter, robust projection fixed at `beta=8`, phase-field term, material floor, volume fraction `0.4`, and four-update budget. The only material-law changes are `material_interpolation=RAMP`, fixed `q=2.4`, and zero continuation updates. Cases were preflight-validated and run sequentially under the `large_cpu` 8 GiB address-space limit, with one thread configured for all four RAMP runs.

## Results

| Physics · grid | SIMP p=3 gray fraction | RAMP q=2.4 gray fraction | Final volume SIMP / RAMP | Peak RSS SIMP / RAMP | Maximum true residual SIMP / RAMP |
|---|---:|---:|---:|---:|---:|
| Elasticity · 2D · 512×256 | 0.0567 | 0.3047 | 0.400 / 0.400 | 210.5 / 209.4 MiB | 1.00e-8 / 9.99e-9 |
| Elasticity · 3D · 64×32×32 | 0.1393 | 0.2816 | 0.400 / 0.400 | 401.4 / 399.7 MiB | 9.89e-9 / 9.75e-9 |
| Heat · 2D · 512×256 | 0.0397 | 0.2542 | 0.400 / 0.400 | 148.3 / 146.8 MiB | 5.11e-9 / 5.12e-9 |
| Heat · 3D · 40³ | 0.3750 | 0.5500 | 0.400 / 0.400 | 123.5 / 121.6 MiB | 8.47e-9 / 9.88e-9 |

RAMP produced a higher gray fraction than SIMP in all four fixed-budget cases, while all runs maintained the target volume and kept the recomputed true residual below `1.0e-8` (rounding shown in the table). Every run stopped at the requested four-update limit; this is an early-screen result, not a converged material-law ranking. The raw compliance values are archived per run but are not compared across SIMP and RAMP because the density-to-stiffness/conductivity mappings differ. Same-law grayness comparisons are directly reported; final topology quality still needs longer continuation, realization, and independent solid reanalysis.

Peak RSS remained below 400 MiB. RAMP wall times are recorded in the manifests, but no timing conclusion is drawn against the previous SIMP runs because those baseline runs did not use the same pinned thread environment.

## Reproduction and archive

Run the four inputs in [`cases/c3-ramp-mma-*.json`](../cases/) sequentially with `python3 tools/scale_runner.py run CASE --executable build/repo-serial/topd2 --tier large_cpu --output-cadence optimization_only`, using one thread and a unique run ID/output directory/manifest path. Cases, histories, linear solve traces, summaries, timing, and manifests are archived under [`docs/assets/data/scale-option-probes-c3/ramp-comparison/`](../docs/assets/data/scale-option-probes-c3/ramp-comparison/). The archive index is in the [C3 data README](../docs/assets/data/scale-option-probes-c3/README.md).
