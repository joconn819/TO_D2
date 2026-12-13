# Elasticity SAND scale probe · 16 × 8 · two loads · 1 update

This is a fixed-budget, single-mesh scale probe. The optimizer trace, independent NAND final-state reanalysis, GNU time memory log, density VTU, and preview are archived here. It is not a convergence result.

Reproduce from the repository root under the 4 GiB cap:

```sh
OMP_NUM_THREADS=1 DEAL_II_NUM_THREADS=1 KOKKOS_NUM_THREADS=1 \
  python3 tests/run_with_memory_limit.py --memory-mib 4096 -- \
  python3 tools/topd2.py run docs/assets/data/sand-elasticity-scale-probes/16x8-two-load/case.json \
  --executable build/repo-serial/topd2 --backend serial \
  --output-dir /tmp/sand-sqp-elasticity-two-load-16x8-scale-probe-1 --gnu-time /usr/bin/time \
  --gnu-time-log /tmp/sand-sqp-elasticity-two-load-16x8-scale-probe-1.resource.txt
```
