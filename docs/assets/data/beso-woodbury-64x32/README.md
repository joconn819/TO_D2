# Woodbury BESO finite-variation archive

Five exact-volume states from the 64×32 connected-BESO cantilever were checked on CPU Serial and the CUDA Kokkos design backend. Each state samples eight legal add/remove swaps. `summary.json` reports held-out sign/rank/regret metrics, CPU/CUDA parity, and separate factorization, local-update, and direct-reanalysis timings.

The estimator is diagnostic only and did not change the optimizer trajectory. The density-weighted sensitivity filter remains the selected BESO reference. deal.II assembly and PDE solves are host-side on both runs.

- [Case input](case.json)
- [CPU run archive](cpu/)
- [CUDA-design-backend archive](cuda/)
- [Summary](summary.json)
- [Full report](../../../../benchmarks/beso-woodbury-multistate.md)
