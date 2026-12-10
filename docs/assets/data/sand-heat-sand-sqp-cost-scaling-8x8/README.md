# 8×8 heat SAND dense-cost probe

This is a five-update, 8×8 CPU Serial measurement probe for the bounded heat
SAND_SQP adapter. It is not a converged topology result: it stops at the
iteration limit with projected stationarity 1.75e3. The final equality residual
is 1.75e-15 and the independently reanalyzed state gap is 2.49e-13.

The run used 145 full-space variables, 81 PDE equalities, and reached KKT
dimension 227. The selected dense-matrix payload estimate is 1,234,232 bytes.
Peak process RSS was 64,556 KiB; elapsed wall time was 0.23 s. This is a small
fixed-budget cost probe and does not qualify convergence or larger-scale use.

Reproduce from the repository root:

```sh
python3 tools/topd2.py run cases/sand-sqp-heat-8x8-cost-probe.json \
  --executable build/repo-serial/topd2 --backend serial \
  --output-dir /tmp/sand-sqp-heat-8x8-cost-probe \
  --gnu-time /usr/bin/time \
  --gnu-time-log /tmp/sand-sqp-heat-8x8-cost-probe/time.txt
```

The `time.txt` measurement was collected with an 8 GiB address-space cap and
one thread for OpenMP, deal.II, and Kokkos.
