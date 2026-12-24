# Can one density threshold meet the L-bracket volume budget?

For the six archived 3D fields below, **no uniform threshold gives a
connected load path within the 40% volume budget**. Five of eight planar
fields admit valid, in-budget surfaces. The highest-volume valid solid
from each of those five fields fails its regional stress bound.

## Connectivity and volume

Every active cell has equal measure. A threshold retains densities greater
than or equal to it. The support along y=1 and traction patch on the notch
at y=0.4 are always restored. As the threshold rises, the connected
component containing both attachments can only shrink until the
attachments separate. A binary search of the distinct density values,
including ties as a group, finds the last connected mask. Its attachment
component gives a lower bound on the cells needed at any connected
threshold. This argument applies to the saved field and specified
thresholding rule. Changing the design or editing the mask changes the
problem.

| 3D grid and density study | Smallest connected component containing both attachments | Allowed cells |
|---|---:|---:|
| 20×20×2 normalized | 251 | 204 |
| 40×40×4 normalized | 1,677 | 1,638 |
| 20×20×2 conservative | 287 | 204 |
| 40×40×4 conservative | 1,963 | 1,638 |
| 20×20×2 portable Serial | 277 | 204 |
| 20×20×2 portable CUDA | 275 | 204 |

The [portable pair](l-bracket-3d-case-realization.md) agrees at 0.35
but differs near separation. The normalized and conservative studies use
different optimization budgets. Their cell counts do not rank optimizers.

For the planar 20×20 designs the minimum counts are 106 and 122 against
102 allowed. On the 40×40 conservative design, the 34 candidate levels
within budget and before separation all fail the planar profile checks.
The imported 2D runner keeps islands and requires one valid final profile.
The 3D runner removes unanchored components. The search checks geometry
individually within the candidate interval because manifoldness need not
vary monotonically.

## Stress on the five largest valid planar masks within budget

| Density study | Grid | Threshold (rounded) | Cells | Compliance | Regional KS | All-cell peak |
|---|---:|---:|---:|---:|---:|---:|
| Normalized | 40² | 0.575223 | 395 | 8604.84 | 1093.17 | 1096.75 |
| Normalized | 80² | 0.556108 | 1611 | 7966.87 | 1432.43 | 1436.71 |
| Normalized | 160² | 0.548320 | 6553 | 1525.30 | 768.24 | 773.22 |
| Conservative | 80² | 0.536747 | 1638 | 16635.55 | 1591.10 | 1591.10 |
| Conservative | 160² | 0.524851 | 6553 | 14983.84 | 1730.60 | 1730.60 |

Use the exact inclusive thresholds in the [archive](../docs/assets/data/bracket-threshold-limits-20261221/limits.json).
Native Gmsh plane-stress reanalysis and independent SciPy Q1 assembly
agree on compliance and all-cell sampled peak to within 6.6e-10 relative.
The independent solve uses the original physical stress region and
aggregation on retained samples. All five regional values exceed the
32.71891 bound. Smaller masks were not screened for stress. These
measurements give no bound on the continuous stress maximum.

## Reproduce

The archived run took 8.23 seconds and 137,800 KiB peak RSS. The native
reanalysis has a 90-second limit per field. Omit the executable argument
to check geometry and connectivity alone. Tests compare the search with
exhaustive enumeration on 40 small seeded grids and check ties, missing
cells and dimension-specific island handling.

```sh
ulimit -v 4194304
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 DEAL_II_NUM_THREADS=1 KOKKOS_NUM_THREADS=1
timeout 180 build/reference-venv/bin/python benchmarks/l_bracket_threshold_limits.py \
  --executable build/repo-serial/projection-bin/topd2
```

## Exhaustive planar stress screen

The [new sweep](../docs/assets/data/bracket-threshold-stress-20261224/)
solves the full-modulus plane-stress problem for every valid in-budget
inclusive threshold in the archived 40² normalized and 40², 80², 160²
conservative fields. It uses the same support/load attachments and planar
profile checks as the earlier search. Isolated islands count toward area.
The stress response uses each case's original aggregation and region.

| Field | In-budget connected levels | Valid profiles | Minimum regional KS |
|---|---:|---:|---:|
| Normalized 40² | 36 | 13 | 1093.01 |
| Conservative 40² | 34 | 0 | — |
| Conservative 80² | 191 | 36 | 1575.68 |
| Conservative 160² | 753 | 164 | 1730.60 |

The bound is 32.7189. No valid candidate satisfies it. The normalized
aggregate and conservative aggregate have different meanings, and neither
screen bounds continuous stress. These results apply to the saved fields
and the specified threshold and attachment rules. Geometry editing or
reoptimization can change the outcome.

```sh
ulimit -v 4194304
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for n in 40 80 160; do
  timeout 600 python3 benchmarks/check_bracket_threshold_stress.py --grid "$n" --output OUT
done
python3 tests/test_bracket_threshold_stress.py
```
