# 512×256 2D heat scale results

Roadmap task [2.A.6](https://joconn819.github.io/TO_D2/plan.html#task-2-a-6) completed the uniform-source, centered-left-sink heat case on 131,072 cells. Both runs use the unit square, 131,841 Q1 state DOFs, the same 5% centered sink interval, target volume 0.4, OC/SIMP, physical filter radius 0.015625 (8 cell widths in x and 4 in y), CPU Serial, one thread, CGJacobi, and 5e-9 requested relative tolerance. The paths differ only in assembled versus generic FEValues matrix-free operator representation. The complete protocol is [`scale-512x256-heat-pair-protocol.md`](scale-512x256-heat-pair-protocol.md).

## Fixed-design parity and two-update probes

The iteration-zero field provides the fixed-design comparison: initial volume fractions are identical at 0.40000000000092018. Initial thermal compliance is 17.794052704806539 for assembled and 17.794052706817016 for matrix-free, an absolute difference of 2.01e-9 and relative difference of 1.13e-10. Both completed two updates, produced the expected files, and kept recomputed residuals below 1e-8. Final compliance differs by 2.30e-11. This passed the fixed-design gate before starting the 20-update runs.

| Two-update probe | Assembled | Generic matrix-free |
|---|---:|---:|
| Wall time | 41.10 s | 130.09 s |
| Peak RSS | 487,268,352 B | 487,059,456 B |
| State solves / iterations per solve | 3 / 1,497–1,557 (mean 1,524.33) | 3 / 1,497–1,557 (mean 1,524.33) |
| Maximum recomputed relative residual | 5.1141e-9 | 5.1152e-9 |
| Compliance, update 0 → 2 | 17.794052704807 → 6.400641269448 | 17.794052706817 → 6.400641269471 |

A first exploratory assembled run at requested tolerance 1e-8 reached 1.0024e-8 recomputed maximum residual. Its complete outputs are preserved in the `exploratory-tolerance-1e-8` archive. The accepted pair uses a tighter 5e-9 request and a 1e-8 recomputed-residual ceiling.

## Twenty-update scale runs

| Measurement | Assembled CGJacobi | Generic FEValues matrix-free CGJacobi |
|---|---:|---:|
| Updates / stop reason | 20 / iteration limit | 20 / iteration limit |
| State solves | 21 | 21 |
| State iterations, min–max (mean) | 1,343–1,659 (1,465.52) | 1,344–1,659 (1,465.52) |
| Maximum recomputed relative residual | 5.1141e-9 | 5.1152e-9 |
| Wall time | 75.05 s | 668.93 s |
| Peak host RSS | 487,174,144 B (464.60 MiB) | 487,100,416 B (464.53 MiB) |
| Preconditioner setup / cumulative apply | 0.0000875 s / 7.9421 s | 0.00432 s / 4.0900 s |
| Thermal compliance, update 0 → 20 | 17.794052704807 → 1.887607778339 | 17.794052706817 → 1.887607778323 |
| Final volume / gray fraction | 0.400000 / 0.498688 | 0.400000 / 0.498688 |
| Maximum design change | 0.1 | 0.1 |

Across all 21 rows, the maximum objective difference is 2.01e-9, and the maximum volume difference is 8.83e-15. All 131,072 cell-average density values differ by at most 5.96e-8; none differ by more than 1e-7. Both runs meet the 60-minute and 48-GiB large-tier limits by a wide margin. They stopped at the fixed 20-update budget with a 0.1 maximum design change, so these are scale runs, not converged heat designs. Wall times are individual observations, not a general performance claim.

The matrix-free heat path is the generic FEValues operator. These results do not measure CUDA kernels. The two operator choices use about the same memory and produce matching responses/densities, while this run shows higher wall time for the matrix-free path; investigate operator costs separately before drawing broader conclusions.

## Archived artifacts

The archive at [`docs/assets/data/heat-512x256-largecpu/`](../docs/assets/data/heat-512x256-largecpu/) includes all five current-schema manifests and their declared outputs: the exploratory run, both two-update parity probes, and both 20-update cases. The 20-update density previews are also linked from the [results page](https://joconn819.github.io/TO_D2/results.html#heat-512x256-largecpu).
