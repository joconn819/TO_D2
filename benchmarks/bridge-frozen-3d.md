# Frozen native bridge-slab design

The native 20×2×4 bridge adaptation uses a passive top deck, bottom end
supports, and a uniform −0.2 traction on the 5 m² top face. The total force
is −1 and its moment about the origin is (−0.5, 2.5, 0). The independent
Q1 check reconstructs the physical density from the saved native design.
It preserves that field on a uniformly subdivided analysis mesh.

| Analysis grid | Compliance | Native relative gap | Force imbalance | Moment imbalance |
|---|---:|---:|---:|---:|
| 20×2×4 | 34.70670 | 4.55e−14 | 2.52e−13 | 6.67e−13 |
| 40×4×8 | 38.53960 | 1.13e−13 | 8.14e−13 | 2.00e−12 |

Both native and independent density mappings agree within 1.2e−16.
Compliance changes by 11.0% under analysis refinement. This six-update
native design is an iteration-limited adaptation. The check freezes the
design and does not establish optimized mesh convergence or reproduce the
published bridge-slab geometry.

[Evidence and resource log](../docs/assets/data/bridge-frozen-3d-20261221/)
are archived. Reproduce with NumPy and SciPy installed.

```bash
ulimit -v 4194304
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 build/reference-venv/bin/python \
  benchmarks/check_bridge_frozen_3d.py \
  --case cases/bridge-local-elasticity-3d.json \
  --design docs/assets/data/bridge-reference-20261216/native-3d-run/bridge-local-elasticity-3d.design.csv \
  --executable build/repo-serial/projection-bin/topd2
```
