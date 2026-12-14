# 32×16 filtered two-load SAND warm-start run

## Outcome

This Serial SAND_SQP experiment completed normally at its configured update
limit. It is a fixed-budget run, **not a stationary design or a mesh-convergence
result**.

| Metric | Result |
| --- | ---: |
| Mesh / design cells | 32×16 / 512 |
| Packed optimizer variables | 2,756 |
| Equality constraints | 2,244 |
| Physical density-filter radius | 0.1875 |
| Initial / final weighted compliance | 9.5736636418 / 7.7167031716 |
| Volume fraction | 0.4000000002 |
| Gray fraction | 0.78125 |
| Updates / stop reason | 2,399 / iteration limit |
| Projected stationarity | 0.91858677 |
| Maximum PDE residual (two loads) | 9.31e−15 |
| Independent per-load NAND compliance gaps | 2.04e−14 / 9.21e−16 |
| Independent weighted NAND compliance gap | 1.06e−14 |
| Independent NAND relative free residual | 0 |
| Wall time / peak RSS | 5:07:22 / 866,808 KiB |

The result is feasible and has accurate state solves and independent NAND
responses, but its stationarity is far above the stopping gate. The objective
decreased by about 19.4% from the warm-start field. This run therefore does
not establish coarse/fine mesh convergence or a converged fine-grid topology.

The limited-memory matrix-free KKT path used memory size 12 and completed
9,599 QP solves. It recorded 108,456 KKT linear iterations, 178,648 matrix
vector products, a maximum relative KKT residual of 9.9992e−8, and two
recovered linear failures. The BFGS magnitude reset threshold was 1e6 and 48
resets occurred. QP solves accounted for 18,393.8 seconds of the 18,441.8
second optimization call.

## Warm-start provenance

The initial field came from the stationary 16×8 filtered uniform-start run
[`16x8-two-load-filter01875-uniform-stationary-673`](../16x8-two-load-filter01875-uniform-stationary-673/README.md).
Its final physical density was conservatively replicated 2×2 into the 32×16
grid, preserving the coarse cell-average volume. The fine-grid filter is
applied again, so this is a physical-density warm start, not an exact
prolongation of optimizer variables or an inherited converged fine-grid
state. The seed has 512 values, mean 0.4, and range about 0.001–0.951.

## Case and runtime

- 2D plane-strain elasticity, generated 32×16 cantilever
- Two equally weighted finite downward edge patches (upper and lower)
- SAND / SAND_SQP, Serial assembled operator, SIMP with penalty 3
- Two-field density filter, physical radius 0.1875, volume fraction 0.4
- 2,400 configured iteration cap; density realization disabled
- One CPU thread; 4 GiB virtual-memory limit
- Exit status 0; wall clock 5:07:22; peak RSS 866,808 KiB

The archived `case.json` retains the original temporary output directory;
supply a new `--output-dir` when replaying it.

## Files

- `case.json`, `resolved.json`: input case and resolved executable settings
- `initial-design.json`, `initial-design.csv`: warm-start seed and staged form
- `history.csv`, `optimization.json`: objective history and SAND diagnostics
- `linear-solves.csv`: state-solve summary
- `final-density.vtu`: final physical density field
- `timing.json`, `resource.txt`, `stdout.json`: timing, process resources, and
  terminal summary

Checksums for the archived case, seeds, and run artifacts are listed in `checksums.sha256`.
