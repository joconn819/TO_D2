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
