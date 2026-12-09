# Large option-stack probes · Stage 2.C.3

These are optimization-only, four-update CPU Serial probes of robust projection, SIMP continuation, phase-field regularization, MMA, and CSR/on-the-fly density-filter storage. Full context and measured comparisons are in [`benchmarks/scale-option-probes-c3.md`](../../../../benchmarks/scale-option-probes-c3.md).

| Pair | CSR | On-the-fly |
|---|---|---|
| Elasticity 2D | [manifest](elasticity-2d/scale-manifest.json) · [history](elasticity-2d/c3-elasticity-2d-csr.csv) | [manifest](elasticity-2d-on-the-fly/scale-manifest.json) · [history](elasticity-2d-on-the-fly/c3-elasticity-2d-on-the-fly.csv) |
| Elasticity 3D | [manifest](elasticity-3d/scale-manifest.json) · [history](elasticity-3d/c3-elasticity-3d-csr.csv) | [manifest](elasticity-3d-on-the-fly/scale-manifest.json) · [history](elasticity-3d-on-the-fly/c3-elasticity-3d-on-the-fly.csv) |
| Heat 2D | [manifest](heat-2d/scale-manifest.json) · [history](heat-2d/c3-heat-2d-csr.csv) | [manifest](heat-2d-on-the-fly/scale-manifest.json) · [history](heat-2d-on-the-fly/c3-heat-2d-on-the-fly.csv) |
| Heat 3D | [manifest](heat-3d/scale-manifest.json) · [history](heat-3d/c3-heat-3d-csr.csv) | [manifest](heat-3d-on-the-fly/scale-manifest.json) · [history](heat-3d-on-the-fly/c3-heat-3d-on-the-fly.csv) |

Each run directory includes its case, resolved case, summary, timing, linear-solve trace, runner logs, and GNU time report. Heat 2D also includes the earlier [bound-7 case and failure logs](heat-2d-infeasible-bound/); its MMA subproblem was infeasible within move bounds, so the completed pair uses a bound of 1000.

## Normal-output mirrors

The same on-the-fly configurations were rerun with normal output. All four optimization histories and solver identities exactly match the optimization-only runs; the final VTUs parse as XML. See [elasticity 2D](normal-output/elasticity-2d/scale-manifest.json), [elasticity 3D](normal-output/elasticity-3d/scale-manifest.json), [heat 2D](normal-output/heat-2d/scale-manifest.json), and [heat 3D](normal-output/heat-3d/scale-manifest.json).

## Fixed-setting OC/MMA comparison

Eight four-update cases compare OC and MMA on all four grids with volume as the only constraint, fixed SIMP `p=3`, fixed projection `beta=8`, and the same on-the-fly filter and linear solver. Per-pair cases and manifests are under [optimizer-comparison](optimizer-comparison/); input files are in `cases/c3-optimizer-*.json`.

## Solver-path screen

The next bounded batch compared alternate iterative solvers/preconditioners against the fixed-setting MMA runs in all four large physics/dimension cases. Four successful alternatives match objective histories within `9.31e-8`, preserve volume and grayness histories, and remain below 401 MiB peak RSS. CGJacobi (2D elasticity, 3,000 cap) and unpreconditioned CG (3D heat, 1,500 cap) first reached their iteration limits; retries with 6,000 and 3,000 steps completed. See the [solver-path report](../../../../benchmarks/solver-path-screen-c3.md), [2D elasticity CGJacobi success](solver-comparison/elasticity-2d/cgjacobi-cap-6000/scale-manifest.json), [3D elasticity CGSSOR](solver-comparison/elasticity-3d/cgssor/scale-manifest.json), [2D heat CGSSOR](solver-comparison/heat-2d/cgssor/scale-manifest.json), and [3D heat CG success](solver-comparison/heat-3d/cg-cap-3000/scale-manifest.json). Initial cap failures are in the sibling `cgjacobi-cap-3000/` and `cg-cap-1500/` directories.

## SIMP/RAMP material-law screen

Four fixed-setting RAMP `q=2.4` cases match the four large volume-only MMA/SIMP cases. All completed four updates and kept true residuals below `1e-8`; RAMP's gray fraction was higher than SIMP's in each grid. Objective values are not compared across interpolation laws. See the [material-law report](../../../../benchmarks/material-law-screen-c3.md) and the [2D elasticity](ramp-comparison/elasticity-2d/scale-manifest.json), [3D elasticity](ramp-comparison/elasticity-3d/scale-manifest.json), [2D heat](ramp-comparison/heat-2d/scale-manifest.json), and [3D heat](ramp-comparison/heat-3d/scale-manifest.json) manifests.

## 20-update RAMP continuation and solid check

The four large grids ran 20 MMA updates with RAMP q continued from 0 to 2.4 over 12 updates, followed by eight updates at q=2.4. Grayness fell relative to the four-update fixed-q screen in every case; all stopped at the update cap. See the [continuation and realization report](../../../../benchmarks/material-law-continuation-20.md) and each pair's [manifest](ramp-continuation-20/elasticity-2d/scale-manifest.json), [manifest](ramp-continuation-20/elasticity-3d/scale-manifest.json), [manifest](ramp-continuation-20/heat-2d/scale-manifest.json), [manifest](ramp-continuation-20/heat-3d/scale-manifest.json).

The 64×32×32 elasticity case also has [normal-output artifacts](ramp-continuation-20/elasticity-3d/normal-output/scale-manifest.json) and a [realized solid archive](ramp-continuation-20/elasticity-3d/realization/). Its STL passed watertightness/manifold checks, and independent solid reanalysis residual and load imbalance were below 1.5e-10.

## 60-update RAMP continuation, repeat, and realized solid

The 64×32×32 elasticity case continued to 60 updates with a 0.01 design-change tolerance, but stopped at the iteration cap with maximum change 0.1. Its normal-output repeat has byte-identical optimization history and matching solve identities/residuals; the VTU produced the archived realized solid. See the [60-update report](../../../../benchmarks/material-law-continuation-60.md), optimization-only [manifest](ramp-continuation-60/elasticity-3d/optimization-only/scale-manifest.json), normal-output [manifest](ramp-continuation-60/elasticity-3d/normal-output/scale-manifest.json), [realization record](ramp-continuation-60/elasticity-3d/realization/c3-ramp-continuation-60-elasticity-3d-realize.realization.json), and [STL](ramp-continuation-60/elasticity-3d/realization/c3-ramp-continuation-60-elasticity-3d-realize.stl).


### MMA move-limit sensitivity (64×32×32 elasticity)

The 20-update RAMP continuation was repeated with `move_limit=0.05`; every update reached that cap, just as the `move_limit=0.1` baseline did. This confirms move-cap sensitivity but does not establish convergence. The process peaked at 421,355,520 B RSS; GNU time recorded 300% CPU because `DEAL_II_NUM_THREADS` was not pinned. Full protocol and interpretation: [`benchmarks/move-limit-sensitivity-c3.md`](../../../benchmarks/move-limit-sensitivity-c3.md). Artifacts: [`move-limit-005/elasticity-3d/`](move-limit-005/elasticity-3d/).


### CGSSOR continuation comparison (64×32×32 elasticity)

A matched 20-update CGSSOR run reproduces the CGJacobi objective, volume, grayness, and design-change histories to roundoff. It reduces mean CG iterations by 36% but takes 13% longer, with similar peak RSS; both cases remain move-bound at the iteration cap. See [`benchmarks/ramp-continuation-cgssor-comparison.md`](../../../benchmarks/ramp-continuation-cgssor-comparison.md) and the [`ramp-continuation-20-cgssor/elasticity-3d/`](ramp-continuation-20-cgssor/elasticity-3d/) archive.


### OC versus MMA RAMP continuation (64×32×32 elasticity)

Matched 20-update OC/MMA cases had volume 0.4, the same move-limit history, and residuals below 1e-8. OC ended with 0.76% higher objective and slightly more gray material; runtime and RSS were within 1%. Both stopped at their fixed iteration caps. See [`benchmarks/ramp-continuation-optimizer-comparison.md`](../../../benchmarks/ramp-continuation-optimizer-comparison.md) and the [`ramp-continuation-20-oc/elasticity-3d/`](ramp-continuation-20-oc/elasticity-3d/) archive.


### OC versus MMA RAMP continuation (512×256 elasticity)

The matched 20-update continuation has residuals below 1e-8 and the target volume. MMA ends with 2.50% lower compliance; OC has slightly lower gray fraction, 2.9% longer runtime, and similar memory. Both stop at the iteration cap with max change 0.1. See [`benchmarks/ramp-continuation-optimizer-2d.md`](../../../benchmarks/ramp-continuation-optimizer-2d.md) and the [`ramp-continuation-20-oc/elasticity-2d/`](ramp-continuation-20-oc/elasticity-2d/) archive.


### Routine 80×40 RAMP convergence and realization

The MMA case met its 0.01 maximum-change tolerance at update 92; its normal-output repeat had a byte-identical history and the threshold STL passed topology and independent-solid checks. The high-cost 64×32×32 case still reaches its move limit, so C4 remains open. See [`benchmarks/routine-ramp-convergence-80x40.md`](../../../benchmarks/routine-ramp-convergence-80x40.md) and the [`routine-80x40/`](routine-80x40/) archive.


### OC versus MMA RAMP continuation (512×256 centered-sink heat)

Matched 20-update cases met the residual tolerance and maintained volume 0.4, but both stopped at their move and iteration caps. The OC output repeat produced a watertight threshold STL; independent solid reanalysis balances generated and sink heat within 8.24e-12. The archive preserves the raw ASCII STL plus a geometry-equivalent binary STL for the viewer. See [`benchmarks/ramp-continuation-optimizer-heat-2d.md`](../../../benchmarks/ramp-continuation-optimizer-heat-2d.md) and [`ramp-continuation-20-oc/heat-2d/`](ramp-continuation-20-oc/heat-2d/).


### OC versus MMA RAMP continuation (40×40×40 heat)

Matched 20-update 3D heat cases maintain volume 0.4 and solve residuals below 1e-8, but both stop at the move and iteration caps. OC ends at thermal compliance 3.296384 and gray fraction 0.2055; MMA ends at 4.162085 and 0.2555. The OC realization is a watertight whole-voxel STL with independent heat-balance error 7.28e-13. See [`benchmarks/ramp-continuation-optimizer-heat-3d.md`](../../../benchmarks/ramp-continuation-optimizer-heat-3d.md) and [`ramp-continuation-20-oc/heat-3d/`](ramp-continuation-20-oc/heat-3d/).
