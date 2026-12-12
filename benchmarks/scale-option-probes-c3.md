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

## Normal-output mirrors

The same four on-the-fly cases were rerun with normal output. They use the same four-update optimizer settings and do not enable realization, so this comparison adds the final density VTU without changing the optimization model or starting STL/reanalysis work.

| Physics / dimension | Optimization-only → normal wall | Optimization-only → normal peak RSS | Normal-output phase | Final VTU |
|---|---:|---:|---:|---:|
| Elasticity · 2D | 116.93 → 117.37 s | 211.0 → 253.9 MiB | 0.150 s | 3.00 MiB |
| Elasticity · 3D | 156.67 → 156.98 s | 401.4 → 401.4 MiB | 0.300 s | 2.70 MiB |
| Heat · 2D | 39.39 → 38.83 s | 149.2 → 207.4 MiB | 0.150 s | 2.45 MiB |
| Heat · 3D | 188.74 → 188.99 s | 125.6 → 191.4 MiB | 0.317 s | 2.68 MiB |

All four normal-output histories, optimization summaries, and state/adjoint solve identities match their optimization-only counterparts exactly; all VTUs parse as XML. The observed wall differences are below 0.6 s and are not a performance claim. Normal output raised peak RSS by up to about 66 MiB in these cases.

## OC versus MMA at fixed material/projection settings

To isolate the optimizer choice, a second matched batch removed the heat mean-temperature constraint and used only the volume bound in both methods. All eight cases use the same on-the-fly filter, robust three-field projection fixed at `beta=8`, SIMP fixed at `p=3`, phase-field regularization, solver, move limit, and four-update budget. Only `optimizer` changes within each pair.

| Physics / grid | OC final objective · gray fraction | MMA final objective · gray fraction | Peak RSS OC / MMA | Maximum true residual OC / MMA |
|---|---:|---:|---:|---:|
| Elasticity · 2D · 512×256 | 119.1273 · 0.0712 | 117.9275 · 0.0567 | 206.5 / 210.5 MiB | 9.99e-9 / 1.00e-8 |
| Elasticity · 3D · 64×32×32 | 4.0769 · 0.1340 | 4.2052 · 0.1393 | 399.3 / 401.4 MiB | 9.98e-9 / 9.89e-9 |
| Heat · 2D · 512×256 | 38.9984 · 0.0311 | 38.2459 · 0.0397 | 144.7 / 148.3 MiB | 5.11e-9 / 5.11e-9 |
| Heat · 3D · 40³ | 77.6999 · 0.3501 | 76.5702 · 0.3750 | 121.9 / 123.5 MiB | 9.72e-9 / 8.47e-9 |

All cases completed four updates, maintained volume `0.4`, and stopped at the iteration limit. Neither optimizer dominates across all four problems in objective and gray fraction. These fixed-budget comparisons qualify the combination on the measured grids; they do not rank convergence speed or final topology quality.

## Higher-budget OC/MMA RAMP comparisons

The OC/MMA RAMP heat comparison now covers 512×256 centered-sink heat. Both methods stop at 20 updates and hit the 0.1 move limit; their residuals are below 5.1e-9. OC finishes with thermal compliance 2.421153 and gray fraction 0.098877; MMA finishes at 2.398833 and 0.091370. The OC realization passes watertightness, orientation, volume, and independent heat-balance checks. See the [2D heat comparison](ramp-continuation-optimizer-heat-2d.md).

The matched 40×40×40 3D heat comparison also stops at 20 updates and the 0.1 move limit. OC ends at thermal compliance 3.296384 and gray fraction 0.2055; MMA ends at 4.162085 and 0.2555. OC is about 1.1% slower with 27.6% higher peak RSS in this one run per optimizer. Its attached voxel STL passes geometry checks, and independent solid-only reanalysis balances heat to 7.28e-13 relative error. This is a fixed-budget screen, not a convergence or quality ranking; see the [3D heat comparison](ramp-continuation-optimizer-heat-3d.md).

The 20-update RAMP OC/MMA comparison now covers both 64×32×32 elasticity and 512×256 elasticity. In 3D, MMA ended at 0.248502 compliance and 0.169189 gray fraction; OC ended at 0.250395 and 0.172241. In 2D, MMA ended at 3.677990 and 0.029556; OC ended at 3.770095 and 0.026520. Thus MMA has lower final compliance in both, while grayness favors MMA in 3D and OC in 2D. Both methods remain move-bound and stop at the fixed update cap. These fixed-budget screens do not rank convergence or final topology quality; see the [3D comparison](ramp-continuation-optimizer-comparison.md) and [2D comparison](ramp-continuation-optimizer-2d.md).

## Interpretation and limits

These are fixed-budget probes, not converged topologies. In the continuation batch, the objective's material law and projection sharpness change during the run, so the initial and final objective values are evaluated under different physical-density mappings and must not be read as a same-model monotonicity check. The final material exponent and projection beta were reached, but a longer continuation/convergence study and independent final-response checks remain necessary. Normal-output mirrors, a volume-only OC/MMA comparison, a first solver/preconditioner screen, a fixed-q RAMP material-law screen, and a matched large-grid one-field/two-field heat filter-mapping screen are now complete. The filter-mapping screen now has matched 20-update 40³ runs; both remain move-bound and differ in the response/grayness tradeoff. See [filter-mapping-heat-3d.md](filter-mapping-heat-3d.md) and the archived full histories. The tested solver paths produced close objective histories; RAMP was grayer than SIMP in each four-update grid. These remain early screening results; longer continuation, realized-solid checks, additional compatible solver settings, and convergence studies remain unqualified. See the [solver-path screen](solver-path-screen-c3.md) and [material-law screen](material-law-screen-c3.md).

The initial 2D heat input used a mean-temperature upper bound of `7`, which made the MMA subproblem infeasible within its move bounds before an update. That failed case, resolved inputs, GNU time output, and application error log are preserved under `heat-2d-infeasible-bound/`. A screening rerun with bound `1000` completed and ended close to the bound in 2D; the configured bound and residual are explicit in the archived input and summary.

The screening run also exposed a scale-runner validation defect: it rejected the mean-temperature adjoint generated for a heat constraint when the objective was thermal compliance. The trace validator now requires and accepts that adjoint when a mean-temperature inequality is present, while retaining the no-adjoint rule for unconstrained thermal-compliance cases. `python3 -m unittest tests.test_scale_runner -q` passes all 30 tests.

## Reproduction

Use `tools/scale_runner.py run` with the matching `cases/c3-*.json` input, the archived run ID, `--tier large_cpu`, `--output-cadence optimization_only`, and the built `topd2` executable. The exact case, resolved case, history, linear-solve trace, optimization summary, timing, GNU time report, and scale manifest for each run are in the archive. The manifests record the source revision, working-tree state, executable hash, measured wall time and peak RSS, and resolved options. Repeat each run sequentially and preserve the 8 GiB address-space limit until the larger high-cost combinations have established a safe memory envelope.

## Next

Task 2.C.3 includes a 512×256 BESO screen, a controlled filter-radius diagnostic, a 100-update extension, and a matched density-weighted sensitivity-filter correction. The 100-update plain-average run worsens compliance to 10.918161 and increases four-neighbor components from 370 to 471. The matched density-weighted 35-update run reduces compliance to 2.767762 and raises the largest-component share to 99.29%. A second matched run doubles the corrected filter radius: total components fall from 313 to 200 and tiny components from 312 to 194 (270 cells), with a 6.8% compliance increase. BESO remains unqualified. See the [BESO diagnostic](beso-large-screen-512x256.md). Four matched 20-update SIMP/RAMP continuation pairs now cover 2D and 3D elasticity and heat; all maintain volume and residual limits but remain at their iteration caps. Different interpolation laws mean their raw objectives are not directly ranked. See the [SIMP/RAMP continuation report](simp-ramp-continuation-20.md). The earlier 64×32×32 RAMP continuation and its normal-output repeat still stop at the 60-update cap with change 0.1; see the [60-update report](material-law-continuation-60.md). Task 2.C.4 is complete: the routine convergence repeat and high-cost capped repeat are archived. A matched 512×256 GCMMA/MMA heat screen now extends from four to 20 updates with the two-field density filter; both runs preserve volume and meet the 1e−8 residual gate but remain move-bound. GCMMA requires 62 state evaluations (216.64 s) versus 21 (30.86 s) for MMA; see the [20-update comparison](gcmma-heat-512x256-20-update.md). A 20-update extension now compares CSR and on-the-fly storage for both optimizers at the same 512×256 heat setting. Optimization histories match byte for byte; on-the-fly reduces peak RSS by 39.7–41.5% with 1.3–4.5% higher observed wall time. Both remain move-bound; see the [filter-storage report](gcmma-mma-heat-filter-storage-20-update.md). Matrix-free/on-the-fly CG-Jacobi variants also complete 20 updates and match assembled objectives within 1.57e−9. Peak RSS is 8.4–9.7% lower but wall time is 6.83×/14.83× higher; preconditioning and scale-performance work remain open. See the [matrix-free report](gcmma-mma-heat-matrix-free-20-update.md). Continue broader compatible option coverage in 2.C.3; tasks 2.D.1–2.D.2 now cover the initial versioned MMA/RAMP restart slice. Once C3 advances, proceed to the 2.D.3 uniform h and Q1/Q2 ladders.
