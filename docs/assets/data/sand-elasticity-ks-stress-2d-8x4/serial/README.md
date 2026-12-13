# Elasticity SAND KS stress pilot

This 8×4 Q1 plane-strain SAND_SQP run combines the volume bound with a quadrature-sampled KS von Mises upper bound. At the 2,000-update cap it is feasible and its independent NAND stress reanalysis matches within 6.72e−15, but projected stationarity is 3.52e−3, above the 1e−6 gate.

Reproduce from the repository root with one thread and a 4 GiB address-space cap:

```sh
ulimit -v 4194304
OMP_NUM_THREADS=1 DEAL_II_NUM_THREADS=1 KOKKOS_NUM_THREADS=1 \
  python3 tools/topd2.py run cases/sand-sqp-elasticity-ks-stress-2d-8x4.json \
  --executable build/repo-serial/topd2 --backend serial \
  --output-dir /tmp/sand-sqp-elasticity-ks-stress-2d-8x4
```

The optimized field, history, resolved case, independent response summary, solve trace, and timing are archived beside this note. Full interpretation is in [`benchmarks/sand-elasticity-ks-stress-constraint.md`](../../../../benchmarks/sand-elasticity-ks-stress-constraint.md).
