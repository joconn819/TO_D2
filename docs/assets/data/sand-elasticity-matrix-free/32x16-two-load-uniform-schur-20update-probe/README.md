# 32×16 uniform-start filtered SAND · 20-update probe

This one-thread Serial probe uses the same two-load plane-strain cantilever,
physical filter radius 0.1875, and low-rank sparse Schur preconditioner as the
stopped 2,400-update uniform-start attempt. It is capped at 20 optimizer
iterations and does not resume or extend the failed run.

| Metric | Result |
| --- | ---: |
| Configured iteration cap | 20 |
| Iteration trace rows | 20 |
| QP solves | 33 |
| GMRES iterations | 66 (2.00 per QP) |
| GMRES matrix-vector products | 132 |
| Maximum KKT relative residual | 4.06e−8 |
| Recovered linear failures | 0 |
| Initial / final compliance | 22.2454 / 20.8782 |
| Final volume fraction | 0.39999 |
| Stop reason | iteration limit |

Per-iteration linear work remains low and residuals stay within the configured
1e−7 tolerance for this first segment. Together with the uniform-start first
step and reconstructed endpoint probes, this shows that the Schur preconditioner
works at the beginning and endpoint. The full-run breakdown must occur later;
its update index was not preserved by the failed run. No alternative
preconditioner is justified by these samples.

## Reproduction

From the repository root, run the archived case with a freshly built Serial
executable and a new output folder:

```sh
python3 tools/topd2.py run docs/assets/data/sand-elasticity-matrix-free/32x16-two-load-uniform-schur-20update-probe/case.json \
  --executable build/repo-serial/topd2 \
  --output-dir /tmp/to-d2-uniform-schur-20update --no-realization
```

## Files

- `case.json`, `resolved.json`: case and resolved settings
- `optimization.json`: per-update GMRES counters, KKT residuals, and objective trace
- `timing.json`: run timing scopes
- `checksums.sha256`: checksums for archived JSON artifacts
