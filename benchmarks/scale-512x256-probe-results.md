# Matched 512×256 probe results

Roadmap task [2.A.3](https://joconn819.github.io/TO_D2/plan.html#task-2-a-3) completed two sequential two-update probes using the frozen settings in [`scale-512x256-pair-protocol.md`](scale-512x256-pair-protocol.md). Both runs used CPU Serial, one thread, normal output, the same 512×256 NAND cantilever, 0.4 volume target, centered 20% edge load, density filter, OC/SIMP, 1e-8 relative linear tolerance, and 3,000 linear-iteration cap. They differ only in operator and solver/preconditioner: assembled CGSSOR versus native CPU MatrixFree CGMG.

| Metric | Assembled · CGSSOR | Native MatrixFree · CGMG |
|---|---:|---:|
| Updates / stop reason | 2 / iteration limit | 2 / iteration limit |
| Optimization DOFs | 263,682 | 263,682 |
| Filter neighbors | 8,939,760 | 8,939,760 |
| Wall time | 66.42 s | 43.76 s |
| Peak host RSS | 558.3 MiB | 560.5 MiB |
| State iterations across 3 evaluations | 967–1,063 (mean 1,020) | 9–11 (mean 10) |
| Maximum recomputed relative residual | 9.990×10⁻⁹ | 6.135×10⁻⁹ |
| Preconditioner setup / application total | 0.0047 s / 17.708 s | 1.019 s / 3.299 s |
| Compliance, iteration 0 → 2 | 22.387255633085 → 12.731308657547 | 22.387255632984 → 12.731308657670 |
| Final volume fraction | 0.400000000000 | 0.400000000000 |

The two objective histories differ by at most 1.34×10⁻⁹ at a common update. Both density files are structured 512×256 cell grids with identical origin, spacing, extents, and cell ordering. Across all 131,072 cells, the maximum absolute density difference is 5.96×10⁻⁸ (no cell differs by more than 1×10⁻⁷). Both manifests pass the updated `benchmarks/scale_manifest.schema.json`, and every declared artifact exists in the archive.

These are instrumentation probes, not converged designs or a performance ranking: both stop at the deliberately fixed two-update budget. The single-run timings should not be used to claim a speedup. The assembled probe used 1,063 CG iterations at worst; review this convergence cost before moving to a 20-update run. The MatrixFree probe reduced state iterations substantially with similar memory. Both runs used a CUDA-enabled build but selected the Serial backend; neither is a GPU timing.

## Archived artifacts

- [Assembled CGSSOR manifest](../docs/assets/data/512x256-matched-probes/assembled/scale-manifest.json) · [density VTU](../docs/assets/data/512x256-matched-probes/assembled/elasticity-cantilever-512x256-assembled-ssor-matched-probe.vtu) · [history](../docs/assets/data/512x256-matched-probes/assembled/elasticity-cantilever-512x256-assembled-ssor-matched-probe.csv) · [linear solve trace](../docs/assets/data/512x256-matched-probes/assembled/elasticity-cantilever-512x256-assembled-ssor-matched-probe.linear-solves.csv)
- [MatrixFree CGMG manifest](../docs/assets/data/512x256-matched-probes/matrixfree/scale-manifest.json) · [density VTU](../docs/assets/data/512x256-matched-probes/matrixfree/elasticity-cantilever-512x256-matrixfree-mg-matched-probe.vtu) · [history](../docs/assets/data/512x256-matched-probes/matrixfree/elasticity-cantilever-512x256-matrixfree-mg-matched-probe.csv) · [linear solve trace](../docs/assets/data/512x256-matched-probes/matrixfree/elasticity-cantilever-512x256-matrixfree-mg-matched-probe.linear-solves.csv)

Next is task [2.A.4](https://joconn819.github.io/TO_D2/plan.html#task-2-a-4), the matched 20-update pair. Keep the same single-thread cap and run sequentially; stop if either path approaches the 48 GiB/60 minute large-run limit or fails the residual/volume checks.
