# Matched 512×256 20-update results

Roadmap task [2.A.4](https://joconn819.github.io/TO_D2/plan.html#task-2-a-4) completed the frozen assembled CGSSOR and native MatrixFree CGMG pair sequentially from clean source commit `f2dedeac19c831b20dab4b9517bfdcc0417f38b3`. Both cases use CPU Serial with one thread, the 512×256 2D NAND cantilever, centered 20% free-edge load patch, volume target 0.4, density filter, OC/SIMP (p=3), relative solver tolerance 1e-8, 3,000 iteration cap, and 20 outer updates. Each run records the initial state and all updates.

| Measurement | Assembled · CGSSOR | Native MatrixFree · CGMG |
|---|---:|---:|
| Outer updates / stop reason | 20 / iteration limit | 20 / iteration limit |
| State DOFs / filter neighbors | 263,682 / 8,939,760 | 263,682 / 8,939,760 |
| Wall time | 358.12 s | 98.31 s |
| Peak host RSS | 375,681,024 B (358.28 MiB) | 375,377,920 B (357.99 MiB) |
| State solves | 21 | 21 |
| State CG iterations, min–max (mean) | 967–2,068 (1,638.14) | 9–34 (23.86) |
| Recomputed relative residual, max | 9.9933e-9 | 9.9786e-9 |
| Preconditioner setup / total apply time | 0.0261 s / 197.412 s | 5.9999 s / 31.854 s |
| Compliance, update 0 → 20 | 22.387255633082 → 3.197691274391 | 22.387255632984 → 3.197691274441 |
| Final volume fraction | 0.400000000000 | 0.400000000000 |
| Final gray fraction | 0.147156 | 0.147156 |
| Final maximum design change | 0.1 | 0.1 |

The maximum objective difference across the 21 common history rows is 8.48e-9; maximum volume difference is 1.55e-14. Comparing the four point values emitted per cell in the VTU density field, the maximum cell-average density difference is 1.1921e-7 (mean 2.7420e-9; RMS 1.1094e-8); 19 cells differ by more than 1e-7. The two paths therefore produce closely matching responses and fields for this case.

This is a fixed-budget scale comparison, not a convergence study. Both runs stopped at 20 updates with maximum design change 0.1, so neither is considered converged. The 358.12 s and 98.31 s wall times are single observations and should not be used alone as a general speedup claim. Both used CPU Serial; CUDA kernels were not used. The host run environment had ample available memory, and peak application RSS was about 358 MiB, far below the 48 GiB large-tier ceiling. Both met the 60-minute budget and the requested residual and volume checks.

## Archived artifacts

Each solver directory includes the case, clean-source scale manifest, resolved case, optimization history, linear-solve trace, timing, GNU time report, VTU density output, stdout, and stderr. The two density previews are in the parent directory.

- [Assembled case](../docs/assets/data/512x256-matched-pair-20/assembled/case.json) · [manifest](../docs/assets/data/512x256-matched-pair-20/assembled/scale-manifest.json) · [history](../docs/assets/data/512x256-matched-pair-20/assembled/elasticity-cantilever-512x256-assembled-ssor-20-update.csv) · [state trace](../docs/assets/data/512x256-matched-pair-20/assembled/elasticity-cantilever-512x256-assembled-ssor-20-update.linear-solves.csv) · [density VTU](../docs/assets/data/512x256-matched-pair-20/assembled/elasticity-cantilever-512x256-assembled-ssor-20-update.vtu)
- [MatrixFree case](../docs/assets/data/512x256-matched-pair-20/matrixfree/case.json) · [manifest](../docs/assets/data/512x256-matched-pair-20/matrixfree/scale-manifest.json) · [history](../docs/assets/data/512x256-matched-pair-20/matrixfree/elasticity-cantilever-512x256-matrixfree-mg-20-update.csv) · [state trace](../docs/assets/data/512x256-matched-pair-20/matrixfree/elasticity-cantilever-512x256-matrixfree-mg-20-update.linear-solves.csv) · [density VTU](../docs/assets/data/512x256-matched-pair-20/matrixfree/elasticity-cantilever-512x256-matrixfree-mg-20-update.vtu)

Next is task [2.A.5](https://joconn819.github.io/TO_D2/plan.html#task-2-a-5), to extend native MatrixFree CGMG beyond 20 updates and record whether design-change convergence occurs.
