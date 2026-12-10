# Connected BESO exact-cycle stop and best-state recovery

## Purpose

The 128×64 connected-BESO fixed-volume trajectory showed a recurring four-design objective cycle. This change records exact binary design states at the target volume, stops when a state repeats with a period of at least two updates, and returns the lowest-compliance exact-volume design seen before the cycle. The summary records the cycle start, period, and selected design update; the CSV remains the unmodified optimization trajectory.

## Results

The CPU and CUDA-backed cases use the same 128×64 plane-strain cantilever, centered 20% end load, full-height clamp, 0.4 target volume, 0.2% swap budget, filter radius 0.075 m, 500-update maximum, and eight-update unchanged-design window. Both detected the same cycle from update 179 to 183, stopped with `beso_cycle`, and restored the best state from update 113. The final density compliance is 2.407191. CPU and CUDA produce identical binary density fields; objective values differ by about 1.1e-14.

The selected mask retains exactly 3,276 cells and has one four-neighbor component, no components of ten or fewer cells, and a watertight STL. Independent solid reanalysis gives compliance 2.413239, p90 width proxy 15 cells, perimeter/solid 0.31258, free residual 3.15e-10, and force imbalance 3.22e-11. Relative to the 120-update 0.2% swap reference, realized compliance improves 0.23%; the p90 width is unchanged. Cycle detection ends 317 updates before the configured cap. It reduces wasted cycling work but does not materially change the design's appearance or qualify BESO convergence.

![Equal-volume BESO swap reference and cycle-selected design](../docs/assets/data/beso-cycle-detection-128x64/comparison.png)

Keep connected BESO experimental and unqualified. Continue with feature-size and mesh-refinement studies, and retain both cycle and best-state metadata when reporting results.

Cases: [CPU](../cases/beso-quality-128x64-swap-budget-0.2-percent-cycle-detect-500.json) · [CUDA](../cases/beso-quality-128x64-swap-budget-0.2-percent-cycle-detect-500-cuda.json). Artifacts: [density, history, STL, and reanalysis](../docs/assets/data/beso-cycle-detection-128x64/README.md).
