# Connected BESO best-visited design under cycling

## Motivation

Connected BESO's 128×64 fixed-volume runs can cycle. A run may finish at an arbitrary worse phase even after visiting a better valid design. The optimizer now retains the lowest-compliance exact-target-volume state during a BESO run. If the terminal state is worse, it restores and re-evaluates that best visited design before exporting results. The optimization summary records `best_design_restored` and `best_design_iteration`; the raw history remains the complete unmodified trajectory.

## Case and result

The CPU Serial run uses a 128×64, 2:1 plane-strain cantilever, centered 20% end load, full-height clamp, target volume 0.4, 0.2% swap budget, filter radius 0.075 m, and 20-update tabu tenure. It reached the 300-update limit. The raw trajectory's best exact-volume objective occurred at update 192 (2.401756); the terminal objective was worse (2.408041). The emitted density uses the best visited design at update 192, and its final reevaluated density compliance is 2.401756. The same case on the CUDA-backed build selected update 192 and produced a binary density field identical to the CPU field; objective values matched within 1.3e-14.

At exactly 3,276 retained cells, the selected STL is watertight and has one four-neighbor component with no tiny islands. Its independent solid compliance is 2.407418, p90 width proxy is 15 cells, and perimeter/solid is 0.31013. Compared with the 120-update 0.2% swap result, solid compliance improves 0.47%, the p90 width is unchanged, and perimeter/solid decreases slightly from 0.31258. This is close to the matched OC/MMA solid responses (2.41121 and 2.40877), but the visual topology is nearly unchanged and the optimizer still did not converge: it reached its iteration cap and had nonzero design change at update 300.

![Selected best visited connected-BESO state versus the 120-update swap-budget result](../docs/assets/data/beso-best-visited-128x64/comparison.png)

This is a safer output policy for cycling runs and a small response improvement, not a convergence or topology-quality pass. Further work must reduce thick junctions without trading away solid response and must provide an objective-based convergence criterion that recognizes cycles.

Artifacts: [archived field, history, STL, and reanalysis](../docs/assets/data/beso-best-visited-128x64/README.md); [case](../cases/beso-quality-128x64-swap-budget-0.2-percent-tabu-20-best-visited-300.json).
