# Matched 8×4 heat SAND/NAND runs

The `sand/` and `nand/` folders archive the resolved case, optimization summary, density VTU, objective history, linear-solve trace, and timing output for the matched CPU Serial runs. The 2D preview in `density.png` is rendered from the SAND VTU's final per-cell density values.

Reproduce from the repository root with an 8 GiB virtual-memory limit and one thread:

```sh
ulimit -v 8388608
OMP_NUM_THREADS=1 DEAL_II_NUM_THREADS=1 KOKKOS_NUM_THREADS=1 \
  python3 tools/topd2.py run cases/sand-sqp-heat-2d-2000iter.json \
  --executable build/repo-serial/topd2 --backend serial \
  --output-dir /tmp/sand-heat-sand-sqp-8x4
```

Run the same command with `cases/nand-heat-oc-sand-reference-2d.json` for the NAND/OC comparison. The current SAND implementation converges at update 411. An active-inequality de-duplication fix supersedes the earlier update-507 artifact; the NAND run reaches its 0.01 design-change tolerance at update 35. Both outputs and the full method limitations are summarized in [`benchmarks/sand-heat-feasibility-restoration.md`](../../../../benchmarks/sand-heat-feasibility-restoration.md).
