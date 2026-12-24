# Half-MBB Q1/Q2 fixed-density response ladder

This initial Stage 2 task 2.D.3 ladder isolates analysis discretization from topology optimization. Every case uses the same 3×1 half-MBB physical rectangle, supports and point load, uniform density 0.5, linear SIMP (p=1), and physical filter-radius setting 0.075. The density is spatially constant, so filtering does not change the field. The h ladders use Q1 meshes 30×10, 60×20, 120×40, and 240×80, and Q2 meshes 30×10, 60×20, and 120×40. Paired rows with matching analysis DoFs are Q1 60×20/Q2 30×10, Q1 120×40/Q2 60×20, and Q1 240×80/Q2 120×40.

All seven solves use CPU Serial, assembled `SparseDirectUMFPACK`, one thread, and the fixed-density reference mode (zero optimization updates). Each process ran sequentially under an 8 GiB virtual-address-space limit. The runner archived actual DoF counts, compliance, the direct-solve trace and recomputed constrained-system residual, phase timing, wall time, and peak host RSS.

| Order | Cells | Analysis DoFs | Compliance | Direct-solve steps | Relative true residual | Wall (s) | Peak RSS (MiB) |
|---|---:|---:|---:|---:|---:|---:|---:|
| Q1 | 30×10 | 682 | 245.892810 | 1 | 3.77e-13 | 0.18 | 61.6 |
| Q1 | 60×20 | 2,562 | 251.504023 | 1 | 7.89e-13 | 0.19 | 65.5 |
| Q1 | 120×40 | 9,922 | 256.454313 | 1 | 1.64e-12 | 0.25 | 85.9 |
| Q1 | 240×80 | 39,042 | 261.238151 | 1 | 3.33e-12 | 0.57 | 194.7 |
| Q2 | 30×10 | 2,562 | 254.545513 | 1 | 1.74e-12 | 0.24 | 67.7 |
| Q2 | 60×20 | 9,922 | 259.274092 | 1 | 3.53e-12 | 0.29 | 91.7 |
| Q2 | 120×40 | 39,042 | 264.002366 | 1 | 7.08e-12 | 0.73 | 201.8 |

The Q1 response rises by 2.23%, 1.93%, and 1.83% over successive refinements. Q2 rises by 1.82% and 1.79%. For the equal-DoF pairs, the Q2 compliance is 1.19%, 1.09%, and 1.05% higher than Q1. The trend is consistent across both orders, but the response has not converged to within 1%; keep this as discretization evidence rather than a converged reference. Residuals are well below the 1e-8 solver gate, and peak RSS is below 202 MiB for the largest cases.

This is a uniform-density solve ladder, not an optimized-design or realized-solid comparison. The point load remains singular in the continuum limit, and the existing Top88 comparison remains specific to its documented Q1 optimized setup. A matched optimized Q1/Q2 pair now uses the same 60×20 density grid and is documented in the [optimized comparison report](mbb-optimized-q1-q2-60x20.md). Next implement MBB-specific threshold realization and plane-stress solid reanalysis, then compare optimized and realized designs across analysis resolutions and include both dimensions.

![Half-MBB Q1 and Q2 compliance versus analysis degrees of freedom](../docs/assets/data/mbb-hp-convergence/compliance-vs-dofs.svg)

Run inputs are in [`cases/mbb-hp-q1-30x10.json`](../cases/mbb-hp-q1-30x10.json) through [`cases/mbb-hp-q2-120x40.json`](../cases/mbb-hp-q2-120x40.json). All seven manifests and solve artifacts are in [`docs/assets/data/mbb-hp-convergence/`](../docs/assets/data/mbb-hp-convergence/). Regenerate the plot with:

```sh
python3 tools/render_mbb_hp_convergence.py \
  --manifest-dir docs/assets/data/mbb-hp-convergence \
  --output docs/assets/data/mbb-hp-convergence/compliance-vs-dofs.svg
```

An independent [matrix-free Q2 solid ladder](mbb-q2-matrix-free-solid.md) now reaches 960×320 under 4 GiB. The native assembled Q2 cap remains unchanged.
