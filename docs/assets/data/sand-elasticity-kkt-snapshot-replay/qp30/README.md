# Bounded SAND KKT preconditioner replay · QP 30

This archive captures one QP from a fresh 20-update-cap, 32×16 two-load
uniform-start SAND run using physical density-filter radius 0.1875. It is a
bounded diagnostic run and does not resume the stopped 2,400-update attempt.
The captured QP is solve index 30 (SQP iteration 17), with 2,756 primal
variables and 2,244 constraint rows. The run reaches the 20-update cap after
33 QP solves; capture does not alter the optimization trajectory.

## Fixed-QP replay

All three methods solve the same captured QP with 1e−7 tolerance:

| Method | GMRES iterations | Retry result | True relative residual | Schur setup | Schur apply | Total replay |
| --- | ---: | --- | ---: | ---: | ---: | ---: |
| Woodbury exact Schur | 2 | δ=0 converged | 1.581e−8 | 0.943 s | 0.038 s | 0.985 s |
| Explicit exact Schur | 2 | δ=0 converged | 1.581e−8 | 3.469 s | 0.142 s | 3.628 s |
| Diagonal Schur | 11,093 total | δ=0 used 10,000 and stopped at 1.465e−7; δ=4.953e−9 then converged in 1,093 | 9.970e−8 | 0 s | 0.012 s | 11.585 s |

The Woodbury method matched the explicit exact Schur in iteration count and
residual, with about 3.7× lower replay time on this QP. Diagonal Schur failed
the first unregularized attempt and required 11,093 iterations across two
retries. No low-rank exact-factor fallback occurred.

The capture run took 29.62 s and peaked at 247,812 KiB. Replay took 16.67 s
and peaked at 756,056 KiB under the 4 GiB address-space cap. The snapshot
records source revision `a459a0e7b6bf664967dcfec9ebf1c4363466fb19`, a clean
tracked tree at configure time, GNU 15.2.0, Release build.

## Limits

This early-to-middle uniform-start QP shows the current Woodbury preconditioner
is effective on this system; it does not explain the later 2,400-update
failure, whose update/QP index and exact matrix were not recorded. This single
snapshot does not qualify a replacement or establish behavior across the
trajectory. No further optimizer continuation was run.

## Reproduction

From the repository root, build serially, then run the copied 20-update case and
replay its selected QP:

```sh
python3 tools/cmake_build.py build/repo-serial \
  --target topd2 kkt_snapshot_replay --parallel 1
ulimit -v 4194304
python3 tools/topd2.py run \
  docs/assets/data/sand-elasticity-kkt-snapshot-replay/qp30/case.json \
  --executable build/repo-serial/topd2 \
  --output-dir build/kkt-preconditioner-replay-reproduction/case-output \
  --no-realization --kkt-snapshot-qp 30 \
  --kkt-snapshot build/kkt-preconditioner-replay-reproduction/qp-30.json
build/repo-serial/kkt_snapshot_replay \
  build/kkt-preconditioner-replay-reproduction/qp-30.json
```

The replay is fixed-system work; the preceding command runs at most 20 outer
updates and captures QP 30.

## Files

- `case.json`: isolated 20-update run input
- `qp-30.json`: exact optimizer-scaled KKT snapshot
- `replay.json`: fixed-QP comparison of all three Schur methods
- `optimization.json`, `resolved.json`, `timing.json`, `linear-solves.csv`: bounded run outputs
- `resource.txt`, `replay-resource.txt`: GNU time records
- `stdout.txt`, `stderr.txt`, `replay-stderr.txt`: process logs
