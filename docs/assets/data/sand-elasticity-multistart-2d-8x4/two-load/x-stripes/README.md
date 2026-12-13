# two-load x-stripes initial-design SAND run

This archived run starts from the structured density in `initial-design.json`; `initial-design.csv` is the staged app input. See the parent multi-start report for stop status and comparisons.

Reproduce from the repository root with a 4 GiB memory cap:

```sh
OMP_NUM_THREADS=1 DEAL_II_NUM_THREADS=1 KOKKOS_NUM_THREADS=1 \
  python3 tests/run_with_memory_limit.py --memory-mib 4096 -- \
  python3 tools/topd2.py run docs/assets/data/sand-elasticity-multistart-2d-8x4/two-load/x-stripes/case.json \
  --executable build/repo-serial/topd2 --backend serial \
  --output-dir /tmp/sand-sqp-elasticity-two-load-2d-8x4-x_stripes
```
