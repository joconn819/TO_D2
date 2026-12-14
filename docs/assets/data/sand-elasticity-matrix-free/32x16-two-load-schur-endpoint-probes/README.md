# 32×16 filtered SAND Schur endpoint probes

These two one-update Serial probes use the same 32×16 two-load plane-strain
elasticity model, physical filter radius 0.1875, limited-memory matrix-free
KKT solver, and exact low-rank sparse Schur factor as the stopped long runs.
They sample the uniform initial point and the saved endpoint of the 2,399-update
warm-start run; they do not resume either optimization.

| Start state | QP solves | GMRES iterations | Restarts | Matvecs | Maximum relative KKT residual | Recovered failures |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Uniform | 1 | 2 | 1 | 4 | 6.24e−14 | 0 |
| Saved endpoint | 2 | 4 | 2 | 8 | 2.12e−13 | 0 |

The endpoint seed is reconstructed from the archived physical-density VTU by
inverting the documented row-normalized filter matrix, then clipping 68 tiny
bound violations to `[0.001, 1]`. The resulting filtered field differs from
the archived endpoint by at most 2.75e−6 per cell (RMS 8.69e−7). Its initial
compliance is 7.7167329, within 2.98e−5 of the archived 7.7167032. The update
begins with 57 active bounds. Both samples converge easily with the existing
Schur preconditioner.

This evidence rules out a persistent endpoint or initial-point breakdown, but
does not identify the difficult intermediate QP states behind the separate
10,000-iteration uniform-start failure or the 11.3-iteration full-run average.
The stopped runs remain stopped. Per-update KKT counters are now written into
new optimization summaries so a future bounded continuation can identify
where GMRES effort rises before another preconditioner is chosen.

## Reproduction

From the repository root, use the built Serial executable and a fresh output
directory. The late case reads its adjacent `late-initial-design.json`. Run either case
from this directory and pass a fresh output folder with `--output-dir`. Each
case is capped at one outer update.

## Files

The `*-case.json`, `*-resolved.json`, `*-optimization.json`, and `*-timing.json`
files capture inputs and measured outputs. `late-initial-design.json` is the
reconstructed optimizer-space seed used for the endpoint probe.
