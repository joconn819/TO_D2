# Connected BESO maximum member-width screen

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
| 12 cells | 0.001 | 8.47815 | 9.8 cells | 0.44261 | Width falls 35%, but solid compliance rises 251% and perimeter rises 42% |

The 0.0002 case stopped on a four-update cycle at update 114 and selected update 108. Its CPU and CUDA binary cell fields are identical; final density objectives differ by 5.2e-14 and solid reanalysis compliance by 1.0e-13. CPU and CUDA both retain the same poor width/response tradeoff. Stronger settings (radius 8, weights 0.02 and 0.5) produced perimeter-heavy fields; independent CG solid reanalysis did not reach the configured tolerance for either field, so they fail the solid-response gate.

![Baseline, mild, and width-reducing BESO fields with realized response and width metrics](../docs/assets/data/beso-width-control-128x64/comparison.png)

The measured width proxy comes from local maxima of the exact Euclidean distance transform with the cell-interface correction. It has about one cell of grid uncertainty and is not a strict maximum-size proof. Independent solid residuals for the 0.0001, 0.0002, and 0.001 cases are 3.52e-10, 4.11e-10, and 4.74e-10, respectively; all are below 1e-8. Their force imbalances are also below 1e-10.

## Conclusion

This prototype does not fix the BESO appearance at a useful response level. Weak weights leave the p90 width unchanged. The weight that visibly thins the design creates an inefficient, high-perimeter load path. Keep the BESO quality gate failed and the option experimental/off by default. The next iteration should implement a mathematically calibrated local-volume constraint and multiplier update (or a published topology-preserving thinning method), then check equal-volume solid response and width on more than one grid before site examples use it as a design result.

Inputs: [`weight 0.0001`](../cases/beso-width-control-128x64-12cells-0001.json), [`weight 0.0002`](../cases/beso-width-control-128x64-12cells-0002.json), and [`weight 0.001`](../cases/beso-width-control-128x64-12cells-001.json). The [`artifact README`](../docs/assets/data/beso-width-control-128x64/README.md) links the selected density, optimization summary, realized solid, and independent reanalysis. The 0.0002 case can be rerun on CUDA with `--backend cuda` to reproduce the archived parity result.
