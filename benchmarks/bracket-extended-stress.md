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
