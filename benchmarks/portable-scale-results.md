# Portable scale results

The [3D heat archive](../docs/assets/data/portable-scale-heat3d-20261216/)
uses the portable Q1 binaries from revision `cf3b12e`, Jacobi, identity
mapping and fixed SIMP. The 40³ mesh has 64,000 cells. Each backend
passed the one-update pilot and 20-update run, including all 21 states.
The maximum objective difference was 1.40e−12 relative; maximum true
residual was 1.47e−12 and volume was 0.4.

| Backend | 20-update wall time | Peak host RSS | Sampled device peak |
| --- | ---: | ---: | ---: |
| Serial | 261.12 s | 184,586,240 B | — |
| CUDA | 50.64 s | 371,769,344 B | 178,257,920 B |

These runs overlapped other builds and scale jobs. Times describe the
recorded environment and are unsuitable for isolated speed comparisons.
The scale path skips assembled references; small-box reference checks are
reported in the [prototype report](portable-heat-elasticity-q1.md).
Device memory is sampled and may miss short peaks. The declared limits
were 600 s for pilots, 3,600 s for full runs, 4 GiB host RSS and 6 GiB
sampled device memory.
