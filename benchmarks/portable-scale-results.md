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

## Elasticity pilots

The [elasticity pilot archive](../docs/assets/data/portable-scale-elasticity-pilots-20261216/)
records the same identity mapping and Jacobi protocol. At 512×256, the
Serial first state missed the 1e−10 true residual gate at 1.20e−10;
the process was stopped. CUDA passed its two states, but the paired
20-update run was skipped.

At 64×32×32 both pilots passed and objective histories matched at
printed precision. The Serial pilot took 194.32 s, projecting 3886 s
for 20 updates, above the 3600 s budget. The full pair was skipped.
These timings overlap other work. The scale gate remains open for
elasticity.

## 2D heat with residual restarts

The [512×256 archive](../docs/assets/data/portable-scale-heat2d-20261216/)
records both pilots and 20-update runs using revision `cf3b12e`, identity
mapping and Jacobi. Both backends completed 21 states. Maximum objective
difference was 4.04e−12 relative; the true residual gate was 1e−10.

| Backend | Wall time | Peak host RSS | Sampled device peak |
| --- | ---: | ---: | ---: |
| Serial | 2748.09 s | 189,362,176 B | — |
| CUDA | 1238.60 s | 364,027,904 B | 176,160,768 B |

The runs overlapped other builds and probes; these are not isolated timings.
The separate elasticity failure records above remain relevant to that revision.

## Residual correction attempt

The [refined 2D elasticity pilots](../docs/assets/data/portable-scale-elasticity2d-refinement-20261216/)
use separate correction vectors at revision `7f6d7dd`. CUDA passes both
states (maximum residual 9.55e−11, 131.43 s); Serial fails the true
residual gate before its first state after 293.44 s. The paired full run
was skipped. The timings overlap compilation and bracket runs. A subsequent
revision retains the correction as a separate component while evaluating the
residual to reduce cancellation; it requires a new pilot.

## High-cost 3D heat

The [paired archive](../docs/assets/data/portable-highcost-heat3d-20261216/)
uses revision `92f9634`, a 40³ grid, MMA, radial filtering, robust
projection and SIMP continuation, and phase-field regularization. Both
pilots and both 20-update runs passed the residual, volume, and exported
field checks. The maximum relative objective gap was 1.45e−12.

| Backend | Full wall time | Peak host RSS | Sampled device peak |
| --- | ---: | ---: | ---: |
| Serial | 181.33 s | 280,596,480 B | — |
| CUDA | 109.71 s | 415,748,096 B | 190,840,832 B |

These runs overlapped compilation and other probes. CUDA transferred
21,560 bytes in 2,695 explicit iteration copies, from the MMA dual mirror;
setup and output transfers are recorded separately. These timings do not
establish isolated speedup. The [scale protocol](portable-scale-protocol.md)
gives the limits and commands.

## High-cost 2D heat

The [paired archive](../docs/assets/data/portable-highcost-heat2d-20261216/)
records the 512×256 high-cost stack at revision `943da0f`. Both pilots
and 20-update runs passed. The maximum relative objective gap was 1.53e−12.
Serial took 1748.16 s and CUDA took 653.72 s. Peak host RSS was
306,622,464 B and 450,408,448 B respectively. The sampled CUDA peak was
228,589,568 B. Other work overlapped the runs, so these times do not
establish isolated speedup.

## Default elasticity, split residual

The [December 20 pilot archive](../docs/assets/data/portable-default-elasticity-20261220/)
records accepted Serial and CUDA pilots in both dimensions. Serial took
548.64 s in 2D and 183.20 s in 3D. Both exceed the 180 s eligibility
threshold for a 20-update run. CUDA took 219.36 s and 37.33 s. The
suite skipped both full pairs under the declared protocol.

## High-cost elasticity pilots

The [pilot archive](../docs/assets/data/portable-highcost-elasticity-20261220/)
records accepted Serial and CUDA runs with robust projection, MMA and
phase-field regularization. Serial took 568.64 s in 2D and 183.47 s in 3D.
CUDA took 214.91 s and 36.49 s respectively. Both Serial times exceed the
180 s eligibility threshold, so the suite skipped the full pairs. Pilot
objective parity was checked separately. Times include the shared host load.
