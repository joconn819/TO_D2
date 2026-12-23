# Connected BESO maximum member-width screen

**Later check.** The [exterior-aware width audit](beso-width-audit.md)
reverses the measured direction of the p90 change on the archived pair.
Use the results here only with their original internal-void convention.
The updated 128×64 tests also retain the full clipped traction interval.

## Motivation and method

The 128×64 connected-BESO design has a p90 local-thickness proxy of 15 cells and broad junctions. This screen adds an optional local-volume ranking term, with a target window radius in cells and a selectable penalty weight. For each cell-centered window, it computes the fourth power of the excess solid fraction above 0.5 and applies its discrete derivative to BESO's sensitivity ranking. The local derivative is accumulated with two-dimensional prefix sums. The option is off by default and is currently restricted to `BESO_CONNECTED` on the supported 2D cantilever.

This is an experimental, p-norm-inspired ranking regularizer, not a reproduction of a published maximum-length-scale constraint and not a strict width guarantee. Qiu et al. describe a BESO maximum-length-scale scheme based on local material-volume constraints aggregated with a global p-norm and a Lagrange multiplier ([2022 paper](https://doi.org/10.1002/nme.6874)). The simplified windows and manually selected ranking weights here need independent mathematical validation before broader use.

## Matched 128×64 results

All cases use the centered 20% load, 40% volume, 0.075 m sensitivity filter, connected binary BESO, 120-update budget, and one-cell-per-volume quantization. The baseline is the cycle-selected equal-volume solid archived in the [cycle report](beso-cycle-detection.md). Each new field retains 3,276 cells, one four-neighbor component, no tiny components, and a watertight realized STL.

| Width window radius | Penalty weight | Solid compliance | p90 width proxy | Perimeter / solid cell | Outcome |
|---:|---:|---:|---:|---:|---|
| Off (baseline) | 0 | 2.41324 | 15.0 cells | 0.31258 | Reference |
| 12 cells | 0.0001 | 2.40943 | 15.0 cells | 0.31258 | No width improvement |
| 12 cells | 0.0002 | 2.42755 | 15.0 cells | 0.31990 | Mild response loss; no width improvement |
| 12 cells | 0.0004 | 2.50976 | 13.0 cells | 0.37118 | Width falls 13%; solid compliance rises 4%; perimeter rises 19% |
| 12 cells | 0.001 | 8.47815 | 9.8 cells | 0.44261 | Width falls 35%, but solid compliance rises 251% and perimeter rises 42% |

The 0.0002 case stopped on a four-update cycle at update 114 and selected update 108. Its CPU and CUDA binary cell fields are identical; final density objectives differ by 5.2e-14 and solid reanalysis compliance by 1.0e-13. The 0.0004 candidate reached its 120-update cap and restored update 44; CPU and CUDA selected identical fields, with density objectives differing by 1.9e-13 and solid reanalysis compliance by 1.6e-12. It is the best tested width/response compromise so far, but it has not converged or passed mesh-refinement checks. A 0.0005 screen was less favorable (solid compliance 2.565, p90 13 cells, perimeter/solid 0.418). Stronger settings (radius 8, weights 0.02 and 0.5) produced perimeter-heavy fields; independent CG solid reanalysis did not reach the configured tolerance for either field, so they fail the solid-response gate.

![Baseline, candidate and high-penalty BESO fields with realized response and width metrics](../docs/assets/data/beso-width-control-128x64/comparison.png)

The measured width proxy comes from local maxima of the exact Euclidean distance transform with the cell-interface correction. It has about one cell of grid uncertainty and is not a strict maximum-size proof. Independent solid residuals for the 0.0001, 0.0002, 0.0004, and 0.001 cases are 3.52e-10, 4.11e-10, 4.07e-10, and 4.74e-10, respectively; all are below 1e-8. Their force imbalances are also below 1e-10.

## Conclusion

The 0.0004 setting is a first useful tradeoff candidate: p90 width decreases 13% for a 4% solid-compliance cost, while perimeter rises 19%. It remains an experimental fixed-budget design, not a quality pass. The 0.001 setting confirms that pushing width down further destroys stiffness. Keep the BESO quality gate failed and this option off by default. The referenced thinning method targets tunnel/cavity complexity and minimum feature size, not the maximum-width problem here ([He et al., 2022](https://doi.org/10.1016/j.finel.2022.103779)). The next implementation step is a calibrated local-volume maximum-length constraint with a multiplier update, followed by equal-volume solid response and mesh-refinement checks.

Inputs: [`weight 0.0001`](../cases/beso-width-control-128x64-12cells-0001.json), [`weight 0.0002`](../cases/beso-width-control-128x64-12cells-0002.json), [`candidate weight 0.0004`](../cases/beso-width-control-128x64-12cells-0004.json), and [`weight 0.001`](../cases/beso-width-control-128x64-12cells-001.json). The [`artifact README`](../docs/assets/data/beso-width-control-128x64/README.md) links the selected density, optimization summary, realized solid, and independent reanalysis. The 0.0002 case can be rerun on CUDA with `--backend cuda` to reproduce the archived parity result.
