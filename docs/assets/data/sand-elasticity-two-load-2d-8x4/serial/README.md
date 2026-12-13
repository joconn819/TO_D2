# Two-load elasticity SAND run

This 8×4 Q1 plane-strain SAND_SQP run uses two equal-weight edge load cases.
The weighted compliance falls from 21.071197 to 7.071873, and the optimizer
stops feasible and stationary after 232 updates. The projected stationarity is
2.7432e−7; the two PDE residual infinity norms are 1.62e−15 and 1.12e−15.
Independent NAND fixed-density reanalysis matches each SAND compliance within
1.1e−14 relative.

Reproduce from the repository root with one thread and a 4 GiB memory cap:

```sh
OMP_NUM_THREADS=1 DEAL_II_NUM_THREADS=1 KOKKOS_NUM_THREADS=1 \
  python3 tests/run_with_memory_limit.py --memory-mib 4096 -- \
  python3 tools/topd2.py run cases/sand-sqp-elasticity-two-load-2d-8x4.json \
  --executable build/repo-serial/topd2 --backend serial \
  --output-dir /tmp/sand-sqp-elasticity-two-load-2d-8x4
```

Files in this directory archive the case, resolved settings, density VTU and
preview, optimization history, full SQP iteration trace, and timing. The
aggregate and per-load metrics are summarized in
[`benchmarks/sand-elasticity-multiload.md`](../../../../../benchmarks/sand-elasticity-multiload.md).
