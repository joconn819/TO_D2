# Fixed regional 2D bracket solid refinement

The 40×40 regional bracket realization is held fixed, including its material
interface, support and load. Each retained cell is subdivided in both
directions. Independent plane-stress Q1 solves use the same 200 kN resultant.

| Subdivision | Solid cells | Compliance | All-cell sampled peak (MPa) | Optimization-region peak (MPa) |
|---|---:|---:|---:|---:|
| 1 | 431 | 110.4111 | 16.078 | 8.994 |
| 2 | 1,724 | 113.1930 | 22.375 | 9.277 |
| 3 | 3,879 | 114.0635 | 27.000 | 11.220 |

The peak approaches the reentrant corner as the mesh is refined. The
finest free residual is 8.9e−12. Both stress measures continue to change,
so the study does not qualify a continuous peak. The finest mesh increases
compliance by 0.77% over the preceding level.

[Results and resource logs](../docs/assets/data/l-bracket-regional-solid-refinement-20261221/)
are archived. Reproduce with NumPy and SciPy installed.

```bash
ulimit -v 4194304
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 build/reference-venv/bin/python \
  benchmarks/l_bracket_material_solid_refinement.py \
  docs/assets/data/gmsh-bracket-solid-materials-20261221/serial --refinement 3
```
