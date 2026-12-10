# Connected BESO local-volume constraint pilot

## Purpose and implementation

The prior fixed width-ranking penalty used score-range normalization and did not represent a constrained maximum. This prototype adds a conservative KS aggregate over clipped square-window solid fractions. Windows intersecting mandatory clamp or load cells are excluded, creating a declared transition band around those attachments. The optimizer uses the local-volume gradient in its Lagrangian ranking and updates a bounded dual multiplier. It activates after the design reaches its target volume so a nearly uniform gradient on the initial solid block does not distort the initial load path. The option is separate from, and cannot be combined with, the older width penalty.

This local-fraction measure is a maximum-length surrogate, not a proof of maximum geometric thickness. The 0.65 limit below is an experimental screen value, not a calibrated geometric conversion.

## Matched 64×32 CPU results

All runs use a 2×1 cantilever, centered 20% right-face traction, full left clamp, 40% volume, connected BESO, radius-6 local windows, linear material interpolation, 80 updates, assembled CGSSOR with requested tolerance 1e-8, one CPU thread, and an 8 GiB process cap. The baseline has local control disabled. The two enabled cases target 0.65 with dual steps 0.05 and 2.0; both use KS tolerance 0.02 and multiplier cap 100.

| Case | Solid compliance | p90 width | Perimeter / solid cell | Worst eligible local fraction | Target volume | Outcome |
|---|---:|---:|---:|---:|---:|---|
| Baseline | 2.86972 | 10.7 cells | 0.53724 | 0.934 | 0.399902 | Reference |
| Dual step 0.05 | 3.16489 | 9.0 cells | 0.53480 | 0.879 | 0.399902 | 10.3% response cost; bound not met |
| Dual step 2.0 | 5.07042 | 11.0 cells | 0.56899 | 0.835 | 0.399902 | 76.7% response cost; width worsens; bound not met |

The final local fractions are recomputed on the selected realized designs and can differ from the last pre-update KS diagnostics in `optimization.json`, especially when best-visited state restoration occurs. The weak-step run restored update 39; the strong-step run restored update 33. All three selected fields retain 819 cells, one four-neighbor component, watertight STL geometry, and solid reanalysis residuals below 5.4e-10. CPU peak RSS ranges from 67.1 to 67.6 MiB.

![Matched BESO local-volume fields and response, width, perimeter and local-fraction metrics](../docs/assets/data/beso-local-volume-64x32/comparison.png)

## CPU/CUDA comparison

The 0.05-step case was repeated on the Nvidia GeForce RTX 4060 Laptop GPU. CPU and CUDA emitted identical binary density fields and realization records. The maximum absolute compliance-history difference is 1.20e-12; volume, multiplier, and KS-violation histories are identical. Independent solid compliance differs by 1.56e-13, and the realized profile records match exactly. This verifies backend parity for the prototype, not its quality.

## Conclusion

The local-volume controller responds to its bound but does not produce a better design. The weak setting gives a modest width reduction at a measurable response cost and leaves the local fraction well above target. Increasing the dual step further degrades response and width before satisfying the bound. Keep BESO's quality gate failed and keep this control experimental. Calibrate the relationship between window fraction and member geometry, then improve the feasible move strategy so local reductions do not destroy load paths or leave the volume target. Require matched equal-volume solid response and grid-refinement evidence before larger 2D or 3D BESO screens.

Inputs and raw results: [baseline](../docs/assets/data/beso-local-volume-64x32/baseline/), [dual step 0.05](../docs/assets/data/beso-local-volume-64x32/dual-step-005/), [dual step 2.0](../docs/assets/data/beso-local-volume-64x32/dual-step-2/), and [CUDA repeat](../docs/assets/data/beso-local-volume-64x32/cuda/). Summary: [metrics JSON](../docs/assets/data/beso-local-volume-64x32/metrics.json).
