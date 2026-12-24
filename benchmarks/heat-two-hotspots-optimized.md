# Two-hotspot heat optimization

The 24×16, 48×32 and 96×64 cases use the simultaneous source regions from the
[full-density reference](heat-two-hotspots-2d-reference.md). Both have a
0.4 volume target, 0.15 physical filter radius, SIMP p=3 and a 150-update
cap. The same NumPy Q1 assembly independently solves the initial and final
physical densities.

| Grid | Initial compliance | Final compliance | Volume | Final reference gap |
|---|---:|---:|---:|---:|
| 24×16 | 20.26327 | 4.14657 | 0.4 | 3.78e−9 |
| 48×32 | 20.64513 | 4.15483 | 0.4 | 8.40e−10 |
| 96×64 | 20.83609 | 4.16329 | 0.4 | See fine-grid reference |

Both runs reach the iteration cap. The final compliance changes by 0.20%
between grids, which does not establish convergence of the design. The
independent final heat balance errors are below 1.2e−13. The reference
checks fixed physical densities and does not reproduce the optimizer.

```sh
ulimit -v 4194304
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python3 tools/topd2.py run cases/heat-two-hotspots-24x16-optimized.json \
  --executable BUILD/topd2 --output-dir OUT --no-realization
python3 benchmarks/check_two_sink_heat.py cases/heat-two-hotspots-24x16-optimized.json \
  OUT/heat-two-hotspots-24x16-optimized.vtu \
  OUT/heat-two-hotspots-24x16-optimized.optimization.json
```

The 96×64 compliance increases by 0.204% relative to 48×32. Both backends
match at the 150-update cap. The three results do not establish convergence.
The [original archive](../docs/assets/data/heat-two-hotspots-optimized-20261216/)
contains the first two grids. The [fine archive](../docs/assets/data/heat-hotspot-96x64-20261224/)
contains both backends and independent responses.
