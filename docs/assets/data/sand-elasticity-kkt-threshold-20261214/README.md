# Bounded KKT threshold diagnostics

Both 32×16 two-load runs use radius 0.1875, fresh L-BFGS history,
at most 20 updates, and a threshold of three total GMRES iterations per QP.
The endpoint case is a **new start** from the reconstructed density seed.

| Start | QPs | Maximum iterations | Retries | Maximum true relative residual | Wall | Peak RSS |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Uniform control | 33 | 2 | 0 | 4.056e−8 | 15.68 s | 205,760 KiB |
| Reconstructed endpoint | 72 | 2 | 0 | 1.562e−10 | 33.91 s | 214,376 KiB |

Both stopped at the iteration limit and reported `no_match`. Neither wrote a
snapshot. Fixed-system replay is skipped until a qualifying snapshot exists.
The stopped long optimization remains stopped. These bounded starts do not
identify the difficult QP in the older failed trajectory.

The archive contains the optimization summaries, per-QP CSVs, resolved cases,
timing summaries, GNU time logs, and endpoint input and seed. The uniform
input is the [QP30 case](../sand-elasticity-kkt-snapshot-replay/qp30/case.json).
The seed comes from the [endpoint probe](../sand-elasticity-matrix-free/32x16-two-load-schur-endpoint-probes/README.md).

## Reproduce

Use a fresh directory and the serialized Release build. From the repository
root, run the following under Bash.

```sh
ulimit -v 4194304
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
cmake --build build/repo-serial --parallel 1 --target test_dense_equality_sqp topd2 kkt_snapshot_replay
run=build/kkt-threshold-reproduction
archive=docs/assets/data/sand-elasticity-kkt-threshold-20261214
mkdir "$run"
python3 tools/topd2.py run docs/assets/data/sand-elasticity-kkt-snapshot-replay/qp30/case.json \
  --executable build/repo-serial/topd2 --output-dir "$run/control" --no-realization \
  --kkt-snapshot-min-iterations 3 --kkt-snapshot "$run/control-snapshot.json"
python3 tools/topd2.py run "$archive/endpoint-case.json" \
  --executable build/repo-serial/topd2 --output-dir "$run/endpoint" --no-realization \
  --kkt-snapshot-min-iterations 3 --kkt-snapshot "$run/endpoint-snapshot.json"
python3 tools/rank_kkt_qps.py "$run/control/"*.optimization.json
python3 tools/rank_kkt_qps.py "$run/endpoint/"*.optimization.json
```
