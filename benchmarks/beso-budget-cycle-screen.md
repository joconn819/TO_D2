# Connected BESO swap-budget and cycle screen

## Question

Can independently limiting equal-volume swaps improve the realized 128×64 cantilever, and does the smaller move budget produce a converged design?

## Setup

All cases use the 2D, 2:1 elasticity cantilever, the centered 20% load patch, full-height clamp, 0.4 target volume, connected four-neighbor BESO, one-field sensitivity filtering, and CPU Serial execution. The three 120-update designs were realized at an identical 3,276-cell volume and reanalyzed with the same solid elasticity solver. Budget cases differ only in their swap or addition control. A second 500-update run used the 0.2% swap budget and an eight-update unchanged-design stability window. A further 500-update case enabled a four-update tabu tenure for cells flipped in equal-volume exchanges.

## Results

| Case | Density compliance | Realized solid compliance | p90 width proxy | Perimeter/solid | Stop |
|---|---:|---:|---:|---:|---|
| Default budgets, 120 updates | 2.63017 | 2.67064 | 19 cells | 0.30159 | iteration limit |
| Swap budget 0.2%, 120 updates | 2.41254 | 2.41883 | 15 cells | 0.31258 | iteration limit |
| Maximum additions 0.5%, 120 updates | 2.58371 | 2.61847 | 19 cells | 0.30525 | iteration limit |
| Swap budget 0.2%, 500 updates | 2.41196 | not realized | — | — | iteration limit |
| Swap budget 0.2%, tabu tenure 4, 500 updates | 2.41094 | not realized | — | — | iteration limit |

The independent swap setting reduced realized compliance by 9.4% and the p90 width proxy by four cells relative to default budgets at fixed retained volume. Its perimeter per solid cell rose 3.6%, so it did not improve every geometric measure. The 0.5% addition cap alone did not reduce the thick-member tail. Both longer runs kept changing through update 500; enabling a four-update tabu tenure changed the final compliance by only 0.04% versus the untabued 500-update run and did not trigger the stability stop. The short tabu experiment therefore does not solve the observed cycling or establish convergence. A longer 20-update tenure with the unchanged-design guard ran 300 updates; its raw terminal density compliance was 2.40804, while its best exact-volume state at update 192 was 2.40176. The optimizer now restores that best visited state before exporting the result, with the selection recorded in the optimization summary. The realized best-state solid has compliance 2.40742, p90 width 15 cells, and perimeter/solid 0.31013. This modest response change does not reduce member width or establish convergence; the run still reached its 300-update cap. See [the best-visited cycle report](beso-best-visited-cycle.md).

All three 120-update solids are watertight, retain one four-neighbor component, contain no components of ten or fewer cells, and use exactly the same 3,276 cells. Their solid reanalyses have free residuals below 4.8e-10 and force imbalance below 6.1e-11. Width is an approximate raster proxy with about one cell of discretization uncertainty.

![Equal-volume realized designs from default, swap, and addition budgets](../docs/assets/data/beso-budget-screen-128x64/metrics.png)

## Conclusion and next work

Independent fixed-volume move controls are now effective and can improve both solid response and the upper-tail width proxy in this case. Connected BESO still fails the convergence and overall topology-quality gates: the 500-update runs remain move-bound, and perimeter worsened in the best-response case. Keep BESO experimental and unqualified. Investigate a stronger anti-cycling/convergence method and refine the member-width and perimeter measures before larger qualification runs.

Artifacts: [archived run data](../docs/assets/data/beso-budget-screen-128x64/README.md). The fixed-volume budget plumbing has CPU and CUDA update coverage; the tabu-enabled connected update regression also passes both backends. The full application comparison was run on CPU only.
