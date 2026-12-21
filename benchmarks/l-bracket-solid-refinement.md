# Fixed 3D bracket solid refinement

The source is the 20×20×2 normalized stress case, thresholded at 0.3.
The same accepted voxel geometry, support, load and unit material are used
at every level. Each voxel is subdivided along all three axes. The study
uses independent SciPy Q1 sharp-solid solves.

| Subdivision | Cells | Compliance | All-cell sampled peak | Optimization-region sampled peak |
|---|---:|---:|---:|---:|
| 1 | 354 | 641.115 | 232.047 | 161.043 |
| 2 | 2,832 | 663.735 | 315.174 | 173.472 |
| 3 | 9,558 | 670.829 | 377.195 | 205.614 |

The all-cell peak moves toward the reentrant corner at (0.4, 0.4).
The optimization-region peak also increases. These results do not support a
converged peak-stress claim. The finest free residual is 4.6e−12 and force
imbalance is 1.1e−11. The finest solve used approximately 625 MiB peak RSS.
The geometry and stress sampling remain grid aligned.

[Results and resource logs](../docs/assets/data/l-bracket-solid-refinement-20261221/)
are archived. Reproduce each level with

```bash
ulimit -v 4194304
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
build/reference-venv/bin/python benchmarks/l_bracket_realized_3d.py \
  --density docs/assets/data/l-bracket-native-stress-3d-normalized-20261216/20x20x2/density.csv \
  --n 20 --nz 2 --threshold .3 --refinement 3
```

The independent refinement is capped at a 60×60×6 bounding grid and a
180-second execution budget per archived run. The capped native 100-update
60×60×6 optimization was not restarted.
