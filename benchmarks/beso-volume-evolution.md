# BESO volume evolution and move-budget screen

## Question

Does an independently controlled target-volume schedule, pair-swap budget, and maximum-addition cap improve the appearance or convergence of the connected BESO cantilever? This is a diagnostic 2D CPU Serial screen, not a qualified research result.

## Protocol

Three 64×32 plane-strain cantilever runs used the same centered 20% right-face load patch, 40% final volume, filter, material law, solver tolerance, and 180-update cap. The two evolving-volume cases reduce the target by 1% per update until 40%, use a 1% pair-swap budget, and separately cap added cells at either 2% or 0.5% per update. The fixed-volume control uses the legacy 2% cell-flip budget. All three archived with the same one-thread, 8 GiB virtual-memory cap. The target is reached at update 88 by the evolving cases.

## Results

| Case | Compliance | Volume | Perimeter / solid cell | Components | Final change | Last-20 response range (normalized) |
|---|---:|---:|---:|---:|---:|---:|
| Fixed target volume | 3.55275 | 0.39990 | 0.42979 | 1 | 0.01953 | 0.1605 |
| Evolving volume, 2% max additions | 2.89702 | 0.39990 | 0.50549 | 1 | 0.01953 | 0.3230 |
| Evolving volume, 0.5% max additions | 2.84063 | 0.39990 | 0.51038 | 1 | 0.00977 | 0.0111 |

The evolving-volume case with a 2% addition cap ends at 18.5% lower compliance than the fixed-volume control, but with 17.6% higher perimeter/solid and larger late objective oscillation. Tightening the independent addition cap to 0.5% reduces late response fluctuation substantially and lowers compliance by a further 1.9%, while perimeter/solid rises slightly. Both evolving cases hit the 180-update limit while still changing; the tighter cap reduces the per-update change but does not establish convergence. All three fields are one component with no islands of ten or fewer cells. Each run's maximum true residual stayed below 1.0e-8; peak RSS was at most 67.6 MiB.

![Three-way comparison of 64 by 32 BESO fields](../docs/assets/data/beso-volume-evolution-64x32/comparison.png)

The image makes the limitation visible: all three are connected binary layouts, yet the evolving cases have broad, blunt members and uneven diagonal webs. Connectivity and a lower compliance number do not make these acceptable topologies. The 0.5% cap stabilizes response history but does not improve the coarse appearance. No design in this screen passes the topology-quality gate.

## Interpretation and next work

Independent target evolution, swap-pair budget, and maximum additions are now selectable controls; leaving the new settings unset preserves the existing fixed-volume behavior. CPU Serial and CUDA unit checks cover the update-budget rules. The CUDA optimizer test executables passed after rebuilding in the configured CUDA environment.

Keep connected BESO marked experimental and unqualified. Next compare realized-solid compliance and member-width distribution against matched threshold-realized OC/MMA fields, add a defensible move/convergence gate, and test larger 2D grids before spending memory on 3D BESO. Evaluate filter and member-width controls against those metrics; do not use component count alone as a quality proxy.

## Artifacts

The [archived run directory](../docs/assets/data/beso-volume-evolution-64x32/README.md) includes case and resolved JSON, history and linear-solve CSVs, density VTU, metrics, timing, residuals, and previews for all three runs. Reproduce using the cases `cases/beso-volume-evolution-64x32.json`, `cases/beso-volume-evolution-64x32-addcap-005.json`, and `cases/beso-fixed-volume-control-64x32-180.json`.
