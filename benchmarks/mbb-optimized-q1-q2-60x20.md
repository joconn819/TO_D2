# Half-MBB optimized Q1/Q2 comparison on a shared design grid

## Frozen setup

Q1 and Q2 analyses use the same 60×20 cell and density grid on the 3×1 half-MBB domain. This keeps the number and location of design variables, physical filter radius, supports, load, and target volume fixed while changing the finite-element order. The case uses a downward unit point load at the lower-left corner, horizontal displacement fixed on the left edge, and a vertical roller at the upper-right corner. It follows the existing Top88-matched Q1 setup: OC, SIMP p=3, 50% target volume, zero minimum density, `1e-9` stiffness floor, filter radius 0.075 (1.5 cell widths), move limit 0.2, 0.01 maximum-change tolerance, and a 500-update cap.

Both runs used CPU Serial, assembled `SparseDirectUMFPACK`, one thread, normal output, and a per-process 8 GiB virtual-address-space cap. Both reached the configured change tolerance and wrote their final density VTU.

## Results

| FE order | Analysis DoFs | Design cells | Updates | Compliance | Volume | Gray fraction (0.05–0.95) | True residual max | Wall (s) | Peak RSS (MiB) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Q1 | 2,562 | 1,200 | 126 | 218.800508 | 0.500000 | 0.3800 | 1.06e-12 | 2.46 | 67.6 |
| Q2 | 9,922 | 1,200 | 205 | 226.610287 | 0.500000 | 0.3258 | 4.57e-12 | 24.52 | 102.7 |

The Q2 response is 3.57% higher. The average absolute difference between the two final cell-density fields is 0.0568, with a maximum difference of 0.6634. At a 0.5 threshold, both retain 50.75% of cells; Q1 has 3 four-neighbor components (4 cells in components of size ≤10), and Q2 has 5 components (7 small-component cells). These threshold metrics are diagnostics, not solid-performance comparisons.

Q1 reproduces the existing Top88 comparison within its documented tolerance; Q2 has no independent literature reference. The designs converge only to the configured 0.01 change tolerance. This matched design-grid pair isolates the analysis-order change more directly than equal-analysis-DoF pairs, but it does not yet compare realized solids. MBB-specific realization and solid reanalysis are not implemented: current elasticity realization accepts cantilevers, and the existing solid solver uses cantilever boundary/load assumptions and plane strain, while half-MBB uses a point load, one roller, and plane stress. Do not treat the Q2 response or threshold metrics as a ranking of usable parts.

![Matched Q1 and Q2 optimized half-MBB density fields on the shared 60×20 design grid](../docs/assets/data/mbb-optimized-q1-q2-60x20/density-comparison.svg)

## Cases and artifacts

The cases are [`cases/mbb-optimized-q1-60x20.json`](../cases/mbb-optimized-q1-60x20.json) and [`cases/mbb-optimized-q2-60x20.json`](../cases/mbb-optimized-q2-60x20.json). Each archived folder under [`docs/assets/data/mbb-optimized-q1-q2-60x20/`](../docs/assets/data/mbb-optimized-q1-q2-60x20/) contains the case, resolved settings, manifest, response history, solver trace, timing, GNU time report, summary, density VTU, and threshold metrics.

## Next

Implement a separate half-MBB threshold-realization and plane-stress solid-reanalysis contract that preserves the left-edge horizontal support, upper-right vertical roller, and corner point load. Then compare optimized and realized fields across the fixed-density Q1/Q2 refinement ladder and add Q2's independent reference checks.
