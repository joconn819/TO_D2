# Matrix-free GCMMA and MMA heat runs · 512×256 · 20 updates

## Purpose

This extends the large 2D heat-optimization screen from assembled CG-Jacobi
to the selectable matrix-free operator path. Both cases use 131,841 Q1
optimization DoFs, a two-field density filter stored on the fly, SIMP p=3,
40% target volume, and 20 updates. The matching assembled baselines use the
same cases, optimizer, filter, and solver settings, changing only the operator
representation.

## Results

| Optimizer | Representation | Final compliance | Volume | Evaluations | Maximum true residual | Wall time | Peak RSS |
|---|---|---:|---:|---:|---:|---:|---:|
| GCMMA | Assembled | 11.270965483 | 0.400000 | 62 | 5.00631e−9 | 219.41 s | 159,678,464 B |
| GCMMA | Matrix-free | 11.270965483 | 0.400000 | 62 | 5.00628e−9 | 1,499.33 s | 146,333,696 B |
| MMA | Assembled | 9.443152452 | 0.400000 | 21 | 4.98855e−9 | 32.26 s | 154,742,784 B |
| MMA | Matrix-free | 9.443152452 | 0.400000 | 21 | 4.98801e−9 | 478.47 s | 139,706,368 B |

The 21-row optimization histories agree closely. Maximum objective differences
are `1.57e−9`; volume differences are at most `1.59e−14`; update differences
are at most `3.22e−14`. State/adjoint solve counts and iteration counts match.
The maximum true-residual difference is `9.56e−12`. GCMMA's largest residual
is slightly above its requested `5e−9` solve tolerance, but remains within the
configured `1e−8` acceptance gate. MMA stays below its requested tolerance.
Both methods preserve volume and remain at the 0.1 move limit after all 20
updates.

Matrix-free lowers peak RSS by 8.4% for GCMMA and 9.7% for MMA relative to the
on-the-fly assembled baselines. Observed wall times are 6.83× and 14.83×
longer, respectively. These are single-run measurements. The result proves
large-case matrix-free availability and close numerical agreement for these
fixed budgets; it does not qualify matrix-free performance, convergence, or
optimizer ranking. The larger solve iteration counts make preconditioning an
important follow-up. These optimization-only runs omitted density fields, so
they add no topology image to the gallery.

## Reproduction and artifacts

Run each case sequentially with a 4 GiB process limit:

```bash
ulimit -v 4194304
python3 tools/scale_runner.py run cases/gcmma-heat-512x256-matrix-free-20-update.json \
  --executable build/repo-serial/topd2 --run-id gcmma-matrix-free-reproduction \
  --tier large_cpu --output-dir build/reproductions/gcmma-matrix-free \
  --output-cadence optimization_only \
  --manifest-output build/reproductions/gcmma-matrix-free/manifest.json
python3 tools/scale_runner.py run cases/mma-heat-512x256-matrix-free-20-update.json \
  --executable build/repo-serial/topd2 --run-id mma-matrix-free-reproduction \
  --tier large_cpu --output-dir build/reproductions/mma-matrix-free \
  --output-cadence optimization_only \
  --manifest-output build/reproductions/mma-matrix-free/manifest.json
```

The complete case manifests, inputs, optimization histories, solve traces,
summaries, timing records, and runner logs are archived under
[`docs/assets/data/gcmma-heat-512x256-matrix-free-20-update/`](../docs/assets/data/gcmma-heat-512x256-matrix-free-20-update/)
and
[`docs/assets/data/mma-heat-512x256-matrix-free-20-update/`](../docs/assets/data/mma-heat-512x256-matrix-free-20-update/).
The manifests identify the executable hash and record the source revision and
worktree state used for each run.
