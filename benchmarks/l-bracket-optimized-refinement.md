# L-bracket optimized stress refinement

The 2D true-notch Q1 plane-stress cases use the same unit load, SIMP law,
physical filter radius 0.075, volume target 0.4, and volume-normalized
log-mean-exp stress bound 32.71891178. Each run uses 100 MMA updates and
feasible line search. These are fixed-budget comparisons; all stop at the
iteration limit.

| Mesh | Final compliance | Final KS stress | Final volume |
|---|---:|---:|---:|
| 40×40 | 419.08874 | 32.718198 | 0.3999521 |
| 80×80 | 421.25168 | 32.718819 | 0.3999825 |
| 160×160 | 419.19275 | 32.718691 | 0.3999852 |

All history rows pass the volume, normalized stress and state residual gates.
The largest state residual on the 160 grid is 6.19e−12. Conservative averaging
of each fine field into the preceding grid gives 97.95% and 99.19% agreement
at threshold 0.5, respectively; mean absolute density differences are
0.01498 and 0.00519. Final compliance changes are +0.516% and −0.489%.
The 160 run used 286,044 KiB peak RSS and 110.55 s wall time. This evidence
does not establish convergence of the optimizer or a continuous stress peak.

The archive includes cases, centers, densities, histories, resource traces and
transfer summaries in [the refinement data](../docs/assets/data/l-bracket-optimized-refinement-20261216/).
The 40 grid is in the earlier [normalized archive](../docs/assets/data/l-bracket-native-stress-normalized-20261216/).
Generate the new meshes with `tools/generate_l_bracket_mesh.py` and run the
corresponding cases with `tools/topd2.py run`. For example:

```sh
ulimit -v 4194304
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 tools/topd2.py run \
  cases/l-bracket-160x160-ks-stress-feasible.json \
  --executable build/repo-serial/verified-bin/topd2 --output-dir /tmp/l-bracket-160
python3 tools/compare_l_bracket_stress_2d.py \
  --coarse docs/assets/data/l-bracket-optimized-refinement-20261216/80x80 --coarse-n 80 \
  --fine docs/assets/data/l-bracket-optimized-refinement-20261216/160x160 --fine-n 160
```

## Independent 3D sharp solids

The independent SciPy Q1 check thresholds each density field, preserves all
support and load face cells, and removes unanchored face connected islands.
It rejects masks whose support and load anchors are disconnected. Stress is
sampled at all eight Gauss points per retained cell, including the notch and
loaded region. These sampled maxima are sensitive to the geometry and
singularities and do not bound the continuous peak.

At threshold 0.3, the 20×20×2 and 40×40×4 masks retain 354 and 2,794 cells.
Their compliances are 641.115 and 654.361; sampled maxima are 232.047 and
310.905. Both pass free residual and vertical force balance gates below 1e−8.
Thresholds 0.5 and 0.7 fail face connectivity on both grids. A full solid
check matches the uniformly scaled native response within 1.32e−12 relative.
The sharp solid calculation is independent of the native ersatz stress
constraint and does not qualify general 3D realization or manufacturing.

Run with NumPy and SciPy installed:

```sh
ulimit -v 4194304
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 benchmarks/l_bracket_realized_3d.py \
  --density docs/assets/data/l-bracket-native-stress-3d-normalized-20261216/40x40x4/density.csv \
  --n 40 --nz 4 --threshold .3 --threshold .5 --threshold .7
```
