# BESO volume-evolution run archive

Three CPU Serial 64×32 cantilever runs compare a fixed 40% target-volume control with a 1% per-update volume ramp and independent 1% pair-swap budget. The evolving cases use separate maximum-addition caps of 2% and 0.5%. Each run used one application thread and an 8 GiB virtual-memory cap, stopped at 180 updates, and reached the same final volume (0.399902).

The results are diagnostic and visually unqualified. The evolving case lowers compliance 18.5% against control but raises perimeter/solid 17.6%; the 0.5% cap reduces late objective fluctuation but the topology remains coarse and move-bound. See the [comparison report](../../../../benchmarks/beso-volume-evolution.md).

Each run folder contains input and resolved JSON, summary, history and linear-solve CSV files, timing and resource records, density VTU, topology metrics, and preview.
