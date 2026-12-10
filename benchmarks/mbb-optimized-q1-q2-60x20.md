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

Q1 reproduces the existing Top88 comparison within its documented tolerance; Q2 still has no independent literature reference. A standalone NumPy/SciPy Q2 SIMP/OC optimization now independently reaches the 0.01 change stop in 165 updates. Its compliance is 225.9780204 versus the application’s 226.6102865 (−0.279%), and both physical volume fractions are 0.5. The mean absolute physical-density difference is 0.02024, RMSE 0.06137, and only 2.33% of cells disagree at a 0.5 threshold. The thresholded fields differ in component count (2 independent, 5 application), so matching compliance does not establish identical topology or a literature reproduction. The independent result has maximum free residual 4.71e-12 and 114,072 KiB peak RSS. The designs converge only to the configured 0.01 change tolerance. This matched design-grid pair isolates the analysis-order change more directly than equal-analysis-DoF pairs. The Q1-designed thresholded mask now has a matched Q1/Q2 plane-stress reanalysis on the same 606-cell realized solid; see the [solid comparison](mbb-threshold-solid-60x20.md). Two uniform realization refinements now compare the same Q1-designed solid at Q1/Q2 on 120×40 and 240×80 cells. The 240×80 realization rung and broader Q2 mesh evidence remain open. Do not treat the Q2 density response or threshold metrics as a ranking of usable parts.

![Matched Q1 and Q2 optimized half-MBB density fields on the shared 60×20 design grid](../docs/assets/data/mbb-optimized-q1-q2-60x20/density-comparison.svg)

## Independent Q2 optimizer check

`benchmarks/mbb_q2_oc_reference.py` independently assembles the Q2 plane-stress operator, computes SIMP compliance gradients, applies the normalized cone density map and its transpose for objective and volume derivatives, and performs an OC multiplier bisection. It does not call deal.II or TO_D2 model or optimizer code. Focused tests include a finite-difference gradient check and direct comparison against the separately implemented frozen-field evaluator.

To reproduce with the project reference environment and the per-process 8 GiB virtual-memory cap:

```bash
ulimit -v 8388608
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  build/reference-venv/bin/python benchmarks/mbb_q2_oc_reference.py \
  --output-dir build/mbb-q2-independent-oc
```

The generated summary checks the 0.01 change stop, physical volume, compliance, and maximum true free residual. The archived application density is compared cell-by-cell; the distinct threshold component counts are retained as a limitation. The output can also be checked with `benchmarks/mbb_q2_reference.py`. Machine-readable results and run resource data are under [`docs/assets/data/mbb-optimized-q1-q2-60x20/q2/independent-oc/`](../docs/assets/data/mbb-optimized-q1-q2-60x20/q2/independent-oc/).

## Cases and artifacts

The cases are [`cases/mbb-optimized-q1-60x20.json`](../cases/mbb-optimized-q1-60x20.json) and [`cases/mbb-optimized-q2-60x20.json`](../cases/mbb-optimized-q2-60x20.json). Each archived folder under [`docs/assets/data/mbb-optimized-q1-q2-60x20/`](../docs/assets/data/mbb-optimized-q1-q2-60x20/) contains the case, resolved settings, manifest, response history, solver trace, timing, GNU time report, summary, density VTU, and threshold metrics. The `q2/independent-oc/` folder adds the independent design/physical density arrays, optimization history, fixed-field residual check, density comparison, run manifest, and resource report.

## Next

Continue solid and broader Q2 mesh evidence beyond the archived resolution rungs; an independent published Q2 reference remains outstanding.
