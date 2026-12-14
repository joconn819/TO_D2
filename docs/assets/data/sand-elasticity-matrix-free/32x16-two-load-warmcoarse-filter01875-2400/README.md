# 32×16 filtered two-load SAND warm-start run (in progress)

This directory preserves the exact case and initial-design inputs for a long
Serial SAND_SQP experiment. It is an input record, **not a completed run or
convergence result**. The optimizer was still CPU-active when this record was
published; no optimization history, summary, final density, or final resource
report had been written.

## Case

- Physics: 2D plane-strain elasticity, generated 32×16 cantilever
- Loads: two equally weighted finite downward edge patches, upper and lower
- Formulation and optimizer: SAND / SAND_SQP, Serial assembled operator
- Design: two-field density filter, physical radius 0.1875, volume fraction 0.4
- Update cap: 2,400; realization disabled
- Runtime environment: one CPU thread and a 4 GiB virtual-memory limit

The warm-start seed came from the stationary 16×8 filtered uniform-start run
[`16x8-two-load-filter01875-uniform-stationary-673`](../16x8-two-load-filter01875-uniform-stationary-673/README.md).
Its final physical density was conservatively replicated 2×2 into the 32×16
grid, preserving its cell-average volume. The fine-grid filter is applied
again during this run, so the seed is a physical-density warm start, not an
exact prolongation of the optimizer's design variables or a carried-over
converged fine-grid state. The seed has 512 values, mean 0.4, and range about
0.001–0.951.

## Files

- `case.json`: input case as launched
- `initial-design.json`: warm-start values and geometry identity
- `initial-design.csv`: staged design consumed by the executable

The archived case retains the original temporary output directory. Supply a
new `--output-dir` when replaying it. Final metrics and resource usage will be
added here only after the active process exits; an error or interrupted run
will be recorded separately from a converged design.

## Input checksums

```text
b60d17d6cf8859fc9cc665c8fd9db836e318918ead80d53c71cb81cd773c5701  case.json
9c8755ab5abc8c77c2711f4c5d0d8e593c0f4589e0da830b8e676344d6ef0061  initial-design.json
8627f448a4536368925838bf61685364f76984f13f883b7b48e094c978164ecf  initial-design.csv
```
