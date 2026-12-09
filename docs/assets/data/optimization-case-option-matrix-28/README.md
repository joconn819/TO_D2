# 28-case optimization option matrix

The previous 24-case suite was extended with one case-level `on_the_fly` filter-storage case for elasticity and heat in both 2D and 3D. The suite completed sequentially on CPU Serial and CUDA design kernels with an 8 GiB per-process limit.

- 28/28 CPU Serial runs passed.
- 26/28 CUDA runs passed; the two native `matrix_free_cpu` cases are Serial-only.
- 26 shared CPU/CUDA histories passed parity.
- Each new filter-storage case resolved `optimization.filter_storage` as `on_the_fly` and reported zero stored CSR neighbor entries.
- The new cases covered small generated cantilevers and volume-to-sink heat problems, not convergence or performance qualification.

See `summary.json` and each `serial/` and `cuda/` case folder for resolved inputs, histories, density fields, timing, and output checks. The source cases are `cases/test-filter-storage-*.json` in the repository.
