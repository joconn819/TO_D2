# L-bracket optimized stress refinement

**Historical 2D optimization fields.** See the [corrected filtered-volume
comparison](l-bracket-filtered-stress.md) for current 2D stress designs.
The 3D results and the checks on saved fields retain their original scope.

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

## Native 2D sharp solid threshold sweep

The corrected native reanalysis samples the global displacement field at
four Gauss points per retained cell. Each threshold preserves load and
support attachments. The table gives compliance and maximum sampled von
Mises stress in the case units:

| Threshold | 80×80 compliance | 80×80 stress | 160×160 compliance | 160×160 stress |
|---|---:|---:|---:|---:|
| 0.2 | 134.898 | 110.686 | 135.056 | 149.731 |
| 0.3 | 146.342 | 121.047 | 145.793 | 164.347 |
| 0.4 | 159.796 | 134.683 | 159.475 | 181.253 |
| 0.5 | 952.521 | 466.173 | 925.843 | 564.693 |
| 0.6 | 12294.696 | 1659.092 | 10957.632 | 1760.013 |
| 0.7 | rejected | point contact | rejected | point contact |

All realized masks pass the free residual and force balance gates of 1e−8.
High thresholds severely reduce stiffness. The sampled peaks vary with
resolution and do not establish a continuous stress bound. The earlier
local-vector stress sampling was invalid; these results use global DoFs.
The [sweep archive](../docs/assets/data/l-bracket-realized-sweep-20261216/)
contains all metrics and rejection reasons. Reproduce, for example:

```sh
ulimit -v 4194304
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 benchmarks/l_bracket_realized_sweep_2d.py \
  --case cases/l-bracket-160x160-ks-stress-feasible.json \
  --field docs/assets/data/l-bracket-optimized-refinement-20261216/160x160 \
  --executable build/repo-serial/verified-bin/topd2 \
  --threshold .2 --threshold .3 --threshold .4 --threshold .5 --threshold .6 --threshold .7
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

## 60×60×6 time limit

The 100-update native run hit its 3,600 s wall limit (exit 124). It wrote
resolved inputs but no final history or density, and the GNU time file was
empty. No 60-grid response or convergence result can be inferred. The
[execution record](../docs/assets/data/l-bracket-3d-60-timeout-20261216/execution.json)
preserves the executable hash and limits. Subsequent case runs stream each
completed history row to a progress CSV, so a capped run can retain its
completed measurements. Density remains a final output.

## Bounded 60×60×6 screen

The separate five-update screen completed in 88.16 s at 1,082,096 KiB peak
RSS. Its progress and final histories match byte for byte. All six rows pass
volume, normalized stress and residual gates. At update five, the 60-grid
compliance is 5584.2736 and KS stress is 168.4653, versus 5557.7012 and
167.1924 on the 40-grid (+0.48% and +0.76%). Both remain move limited at
0.02. This comparison uses equal update budgets and does not establish
convergence.

The independent 60-grid sharp-solid check at threshold 0.3 reports compliance
554.6217, sampled peak stress 366.0427, free residual 6.11e−12 and vertical
force imbalance 1.70e−11. Thresholds 0.5 and 0.7 disconnect the anchors.
This is the early five-update field; the sharp and ersatz responses differ.
The original 100-update run remains timed out. See the
[screen archive](../docs/assets/data/l-bracket-3d-60-screen-20261216/).
