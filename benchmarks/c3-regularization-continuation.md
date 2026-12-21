# Large-grid regularization weight schedules

Task 2.C.3 now distinguishes fixed and continued weights for active
regularization on the four large CPU grids. With regularization disabled
no weight schedule applies. The inventory keeps the 128 original option
pairs and adds 18 valid pairs per schedule. This gives 164 per grid.
The portable fixture retains its earlier switch inventory.

A continued case counts only when the saved CSV has consecutive evaluations
from zero through the full schedule, with the expected weight at every
row, and the manifest passes the residual and final volume gates. The
initial four Serial probes use four MMA updates, robust projection at
beta 8, SIMP p=3, on-the-fly filtering and phase-field regularization.
All four histories show 0.04, 0.06, 0.08, 0.08, 0.08. Each ends at
volume fraction 0.4 and maximum design change 0.1 at the iteration limit.

| Case | Grid | Largest recomputed residual | App RSS, MiB | App wall time, s |
|---|---|---:|---:|---:|
| Heat | 512×256 | 5.13e-9 | 149.9 | 26.45 |
| Heat | 40³ | 4.57e-9 | 123.8 | 91.59 |
| Elasticity | 512×256 | 5.31e-9 | 212.6 | 78.83 |
| Elasticity | 64×32×32 | 4.97e-9 | 402.3 | 81.26 |

These are switch checks. Compilation overlapped part of the last run,
so times are resource records only. The executable from `015bf5e1` has
SHA-256 `45338843d78135918c575484df414054986e7d92d48ec322376786d11d2a7365`.
See the [archive](../docs/assets/data/c3-continued-phase-field-20261221/)
for manifests, histories, traces and execution logs.

Each case has a 360-second timeout and a 4 GiB address-space cap. Run
the two schedules sequentially in fresh output directories. The second
schedule contains six two-update probes per grid for the remaining pairs.

```sh
python3 tools/c3_run_schedule.py cases/c3-regularization-continuation /tmp/c3-weights \
  --executable build/repo-serial/projection-bin/topd2
python3 tools/c3_run_schedule.py cases/c3-weight-pairs /tmp/c3-weight-pairs \
  --executable build/repo-serial/projection-bin/topd2
python3 tools/c3_manifest_coverage.py docs/assets/data --output /tmp/c3-coverage.json
```

## Pair coverage after the follow-up runs

All 24 two-update cases finished under the 360-second and 4 GiB caps.
Their weight sequences are 0.04, 0.06 and 0.08. All 88 recorded solves
pass the recomputed residual gate, with maximum 4.96e-9. Every history
row passes the volume gate. Peak app RSS was 227.4 MiB and the longest
app run took 60.21 seconds. Runs were sequential, using the same frozen
binary as the four preliminary probes. A separate build overlapped the
batch, so these times are unsuitable for speed comparisons.

Each of the four grids now covers 164 of 164 pairs in the defined
five-axis inventory. These are cumulative measurements over archived
versions. They do not requalify every pair on the latest build, test
higher-order combinations, or demonstrate optimizer convergence.
The 2D elasticity regularization gradient was corrected after the
original 128-pair screen. See the [correction](elasticity-regularization-gradient.md).
The [coverage index](../docs/assets/data/c3-weight-pairs-20261221/coverage.json)
maps every observed pair to its source manifest. The
[summary](../docs/assets/data/c3-weight-pairs-20261221/summary.json)
lists resources and stop conditions.

## Fixed weights after the 2D elasticity gradient correction

On the same frozen executable, 21 sequential 512×256 probes crossed all
seven mappings with gradient, double-well and phase-field penalties.
The [new inventory](../docs/assets/data/c3-fixed-elasticity-recheck-20261221/coverage.json)
covers all 45 pairs involving those penalties and all 18 involving the
fixed schedule. The selected OC/MMA and material combinations vary by
case. This screen checks pair coverage only.

All 63 history rows have weight 0.08 and volume fraction within 1e-12
of 0.4. All 75 recomputed relative residuals pass, with maximum 4.74e-9
(rounded up). Peak app RSS was 229.34 MiB and the longest app run took
19.75 seconds. Each run stopped at the requested two updates.
See the [run summary](../docs/assets/data/c3-fixed-elasticity-recheck-20261221/summary.json).

```sh
python3 tools/c3_run_schedule.py cases/c3-fixed-elasticity-recheck /tmp/c3-fixed \
  --executable build/repo-serial/projection-bin/topd2
python3 tools/c3_archive_pairs.py /tmp/c3-fixed /tmp/c3-fixed-archive
python3 tools/c3_manifest_coverage.py /tmp/c3-fixed-archive --output /tmp/c3-fixed-archive/coverage.json
```
