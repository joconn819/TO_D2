# Elasticity SAND stress run with BFGS magnitude restart

This is the 8×4 Q1 plane-strain KS stress-constrained SAND_SQP pilot with a
BFGS reset threshold of `1e8`. The solver restarts its BFGS matrix four times
and reaches feasible and stationary status after 1,679 updates. Compliance is
9.870476, volume is 0.4, projected stationarity is 7.679e−7, and the stress
response is 1.75000003494 against the 1.75 bound. The independent NAND stress
and compliance gaps are 3.30e−15 and 2.52e−15 relative.

Reproduce from the repository root with one thread and a 4 GiB memory cap:

```sh
OMP_NUM_THREADS=1 DEAL_II_NUM_THREADS=1 KOKKOS_NUM_THREADS=1 \
  python3 tests/run_with_memory_limit.py --memory-mib 4096 -- \
  python3 tools/topd2.py run cases/sand-sqp-elasticity-ks-stress-2d-8x4.json \
  --executable build/repo-serial/topd2 --backend serial \
  --output-dir /tmp/sand-sqp-elasticity-ks-stress-2d-8x4
```

This comparison supports stationarity for one starting design; the higher
final compliance than the prior no-restart run does not establish topology
quality or a global optimum. See
[`benchmarks/sand-elasticity-ks-stress-constraint.md`](../../../../../../benchmarks/sand-elasticity-ks-stress-constraint.md)
and the archived no-restart baseline in the parent directory.
