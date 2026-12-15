# Large projected elasticity solve reuse

The 512×256 high-cost elasticity case reached its 350-update cap in both
the preserved baseline and updated runs. Their history files are byte-identical.
Both ended at volume 0.4, compliance 3.22556536, and maximum design change
0.1. The 0.01 convergence tolerance remains unmet.

State solves fell from 701 to 353. The maximum recomputed residual was
4.99e−9 in both runs. Wall times were 3,553 and 2,241 seconds. These
single runs overlapped other work and do not establish a controlled speedup.
The [comparison and run artifacts](../docs/assets/data/c3-convergence-reuse-20261215/summary.json)
record the measurements.

## Move-limit screen

An exploratory 256×128 MMA screen used a 550-update cap. At update 350,
none of the 0.1, 0.05, or 0.03 limits met the 0.01 change tolerance.
The 0.05 and 0.03 runs later reached tolerance at updates 520 and 378.
These later results exceed the 350-update qualification cap and do not
qualify the large case. The [screen data](../docs/assets/data/mma-move-screen-20261215.json)
include the values at update 350.

The large-grid 0.03 candidate retains the 350-update and 3,600-second limits.
The separate large OC screen retains a 750-update and 3,600-second limit.
