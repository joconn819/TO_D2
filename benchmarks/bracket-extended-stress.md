# Extended principal-stress probes

The conservative 2D cases were extended to 100 updates with a 300 s
per-run cap. Both builds completed. Independent Q1 reanalysis verifies
the sampled bounds and responses. The minimum-principal pair passes
trajectory parity with a maximum density gap of 2.76e−11. The
maximum-principal pair fails with a gap of 0.01145. Its first history
failures occur at updates 64 for KS, 67 for compliance and 75 for
maximum design change. The reason for the divergence remains open.

The 3D warm-started 100-update Serial probes exceeded the same time cap.
The maximum-principal run recorded update 80 and the minimum-principal
run recorded update 90. Both partial histories satisfy the reported
KS and volume bounds. Neither produced a final density field. The CUDA
pairs were skipped after the Serial eligibility failures. No convergence
or independent final-state result is claimed for these probes.

The [2D archive](../docs/assets/data/bracket-conservative-2d-100-20261224/)
and [3D partial archive](../docs/assets/data/bracket-warm-100-20261224/)
retain the evidence.

```sh
export OPENBLAS_NUM_THREADS=1 TOPD2_ELASTICITY_COLORING=1
python3 benchmarks/audit_bracket_principal_2d_40.py OUT2 --conservative --updates 100
python3 benchmarks/audit_bracket_timeout.py cases/l-bracket-3d-maximum-principal-warm-100.json \
  docs/assets/data/bracket-warm-100-20261224/maximum-serial/*.progress.csv
```

The 3D limit remains 300 s per probe. A longer run or new hardware needs
an explicit budget decision. The partial histories cannot establish
final sampled-stress feasibility.

## 2D maximum-principal line search

Optional `TOPD2_GMSH_BRACKET_LINE_SEARCH_TRACE=PATH` records each candidate.
The traced histories match the original 100-update runs exactly on each
backend. The first different accepted step occurs at update 75. Serial
accepts 0.125 with stress 31.10083, while CUDA accepts 0.5 with stress
31.10005. The Serial 0.25 candidate has stress 31.10353, just above the
allowed 31.10344 including tolerance. Candidate responses had already
diverged before this step. The trace locates a decision and does not
establish the source of the earlier differences.

```sh
python3 benchmarks/compare_bracket_line_search_2d.py \
  docs/assets/data/bracket-line-search-2d-20261224
```

The [trace archive](../docs/assets/data/bracket-line-search-2d-20261224/)
contains both candidate histories and replay checks.

## 2D tighter state tolerance

Repeating the maximum-principal case with CG tolerance 1e−12 reduced
the final density gap from 0.01145 to 0.00479. Both runs satisfy the
sampled bound and independent Q1 reanalysis. The trajectory still fails
the existing parity gate. Tightening the state solve alone does not
resolve the discrepancy.

```sh
OPENBLAS_NUM_THREADS=1 python3 benchmarks/audit_bracket_principal_2d_40.py \
  docs/assets/data/bracket-tight-2d-100-20261224 --conservative --updates 100 --mode maximum --tag tight
```

The [tight-tolerance archive](../docs/assets/data/bracket-tight-2d-100-20261224/)
contains the two histories and independent audit.
