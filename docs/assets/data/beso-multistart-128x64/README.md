# Density-weighted BESO multi-start archive

This archive contains the selected density-weighted-filter comparison for the 128×64 cantilever. The four-column PNG and `solid-metrics.json` summarize the full-solid context plus connected random seeds 17, 29, and 41. Each seed folder includes the exact case JSON, Serial history, optimization/realization/reanalysis summaries, timing, and realized STL. `cuda-seed17/` contains the matched CUDA-selected history, STL, and response summaries.

The full-solid starting field is contextual and starts at full volume. The three seeded initializations start at the target volume. All final solids retain 3,276 cells. Every optimized run stops at the fixed 55-update budget and remains unqualified for convergence and topology quality. See [`benchmarks/beso-connected-random-multistart-128x64.md`](../../../../benchmarks/beso-connected-random-multistart-128x64.md).
