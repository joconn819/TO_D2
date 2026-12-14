# 32×16 uniform-start filtered SAND · 100-update probe

This Serial, one-thread probe uses the same two-load plane-strain cantilever,
physical filter radius 0.1875, and low-rank sparse Schur preconditioner as the
stopped 2,400-update uniform-start attempt. It is capped at 100 optimizer
iterations; it does not resume the stopped attempt.

| Metric | Result |
| --- | ---: |
| Configured cap / recorded outer rows | 100 / 100 |
| QP solves | 192 |
| GMRES iterations / QP | 384 / 2.00 |
| GMRES matrix-vector products | 768 |
| Maximum KKT relative residual | 4.06e−8 |
| Recovered linear failures | 0 |
| Active bounds over trace | 0–2 |
| Initial / final compliance | 22.245393 / 16.823865 |
| Final volume fraction | 0.3999997 |
| Optimization-loop wall time | 182.28 s |
| Stop reason | iteration limit |

Each of the 192 QP solves took exactly two GMRES iterations. Two active bounds
appear only at outer rows 95–97; those rows also take two iterations per QP,
with residuals below 7.5e−12. The largest residual, 4.06e−8, occurs earlier at
row 9, then decays to 2.78e−12 at row 99. No linear failures were recovered.

This establishes that the current Schur preconditioner remains effective
through the first 100 uniform-start updates, including the first active bounds.
It does not explain the later failure of the 2,400-update attempt, nor the
11.3-iteration average from the separate warm-start trajectory. The warm-start
100-update diagnostic was interrupted before a summary was written and produced
no checkpoint. No preconditioner change is qualified by these results.

## Reproduction

From the repository root, use a fresh Serial executable and output directory:

```sh
python3 tools/topd2.py run docs/assets/data/sand-elasticity-matrix-free/32x16-two-load-uniform-schur-100update-probe/case.json \
  --executable build/repo-serial/topd2 \
  --output-dir /tmp/to-d2-uniform-schur-100update --no-realization
```

## Files

- `case.json`, `resolved.json`: case and resolved settings
- `optimization.json`: per-update KKT/GMRES counters and objective trace
- `timing.json`: run timing scopes
- `checksums.sha256`: checksums for archived JSON artifacts
