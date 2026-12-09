# 512×256 MatrixFree convergence extension

Roadmap task [2.A.5](https://joconn819.github.io/TO_D2/plan.html#task-2-a-5) extended the clean-source native MatrixFree CGMG case from 20 to 100 updates, with a 0.01 design-change tolerance, preserving the same one-thread CPU Serial setup and 512×256 NAND cantilever settings as the matched pair. The run used source commit `f2dedeac19c831b20dab4b9517bfdcc0417f38b3` and completed in 408.29 s at 375,107,584 B peak host RSS (357.73 MiB).

| Measure | Result |
|---|---:|
| Updates / stop reason | 100 / iteration limit |
| Compliance | 22.387255632984 → 2.986067108767 |
| Final volume fraction | 0.400000000000 |
| Final gray fraction | 0.117523 |
| Final maximum design change | 0.1 |
| State solves | 101 |
| CG iterations per state solve | 9–34 (mean 23.86) |
| Maximum recomputed relative residual | 9.9786e-9 |
| Peak host RSS / elapsed time | 357.73 MiB / 408.29 s |

The design remained move-limited through the full 100-update budget and did not satisfy the 0.01 design-change tolerance. This confirms a stable solve beyond the initial 20 updates, but it is not convergence evidence. The fixed-design objective continued to fall and gray fraction decreased; optimization and continuation settings need further study. The run remained far below the 48-GiB and 60-minute large-tier limits, with no solver residual failure.

## Archived artifacts

- [Reproduction case](../cases/elasticity-cantilever-512x256-matrixfree-convergence.json)
- [Scale manifest](../docs/assets/data/512x256-matrixfree-convergence/scale-manifest.json)
- [Iteration history](../docs/assets/data/512x256-matrixfree-convergence/elasticity-cantilever-512x256-matrixfree-convergence.csv)
- [State-solver trace](../docs/assets/data/512x256-matrixfree-convergence/elasticity-cantilever-512x256-matrixfree-convergence.linear-solves.csv)
- [Density VTU](../docs/assets/data/512x256-matrixfree-convergence/elasticity-cantilever-512x256-matrixfree-convergence.vtu) · [density preview](../docs/assets/data/512x256-matrixfree-convergence/density.png)

The next Stage 2 item is task [2.A.6](https://joconn819.github.io/TO_D2/plan.html#task-2-a-6): establish the missing large 2D heat coverage, beginning with one validated 512×256 case and separate assembled and matrix-free iterative variants.
