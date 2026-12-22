# Separate loads for compliance, displacement and stress

The [named case](../cases/elasticity-scoped-response-constraints-2d.json)
minimizes upper-patch compliance and bounds upper-patch KS stress. The
lower-patch state contributes only a displacement magnitude limit. Both
patches load the right edge of a left-clamped plane-strain cantilever.
The [worst-case limits](../cases/elasticity-worst-response-constraints-2d.json)
use weighted compliance and two separate maxima. Both examples use 8×4
Q1 elements, a 0.38 physical filter radius and one shared 40% material
limit. The material and loads are normalized. The KS bound is conservative
over the quadrature samples only.

## Case syntax

- Use `load.aggregation` with `weighted_sum`, `worst_case` or `single`.
  For `single`, set `load.objective_case` to a declared load name. Every
  load still has a state solve at each design evaluation.
- Give each bound either `load_case` for one named response or
  `load_aggregation` for a weighted sum or the largest raw value. The
  latter takes `weighted_sum` or `worst_case`. Declare positive case
  weights summing to one. Only weighted sums use them. For compatibility,
  bounds without a selection on an existing weighted objective inherit
  weighted aggregation. Other objectives require explicit bound selection.
- The first declaration wins an exact tie in a maximum. The value and
  total derivative are selected together. Negative projected displacement
  stays signed. An upper bound of −32 requires a projection of −32 or less.
  Use magnitude to bound motion independent of direction.
- The generated 2D NAND MMA path accepts one projection or magnitude limit
  and one KS von Mises limit alongside volume. Stress requires assembly.
  Each applicable response shares its load's state. A named bound skips
  the adjoint on all other loads. Use `validate --explain` to inspect the
  physical patches, objective participation and effective constraints.
- The optimization JSON records the load selection, initial and final
  responses, and each normalized residual (value minus bound divided by
  scale). The response-constraints CSV records each evaluation. Positive
  residuals signal violations. A design that hits its iteration limit
  needs a separate feasibility check.

## What the Serial histories show

![Stress relative to each upper bound over 80 updates](../docs/assets/data/elasticity-load-scopes-20261222/stress.png)

| 80-update run | Compliance objective | Point response / bound | KS stress / bound | Volume |
| --- | ---: | ---: | ---: | ---: |
| Worst-case limits | 24.0906 → 13.8860 | −32.00007 / −32 | 2.399998 / 2.40 | 0.400000 |
| Named limits | 13.2914 → 7.8203 | 47.4111 / 64 | 1.549996 / 1.55 | 0.399998 |

In the first row the upper-patch displacement controls the signed limit.
The lower-patch value is −47.9060. The lower patch controls stress while
the upper patch reaches only 1.6448. In the second row the optimizer
uses the upper-patch compliance directly. It still solves the lower
load, whose final compliance is 27.6435. The first run uses 486 solves
and the second 324, both including 162 state solves.

The final checks pass, but intermediate designs can be infeasible.
The worst-case run exceeded the normalized stress tolerance in 32 of
81 evaluations. The named run exceeded it in 37. Maximum overruns were
12.61% at update 9 and 8.37% at update 7 respectively. Both runs stop
at the update cap. The different objectives and bounds preclude ranking
these designs by the compliance column.

The adverse controls use radius 0.25, equal to one cell width. A magnitude
limit of 34 with a 0.1 move limit fails the first MMA subproblem. A separate
40-update run with projection limit −19 and stress limit 3 finishes at
3.07027, a 2.34% stress violation. Its displacement is feasible. Each
inequality must pass independently. The bounded examples establish
response selection and derivative use. They do not establish that MMA
will recover feasibility for other limits.

## Reproduction

Run the short controls with the reference Python environment installed.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 DEAL_II_NUM_THREADS=1
python3 tools/topd2.py validate cases/elasticity-scoped-response-constraints-2d.json --explain
for b in serial cuda; do
  python3 benchmarks/run_elasticity_load_scopes.py /tmp/scopes/$b --backend $b
  build/reference-venv/bin/python benchmarks/check_elasticity_load_scopes.py /tmp/scopes/$b
done
build/reference-venv/bin/python benchmarks/check_elasticity_load_scopes.py /tmp/scopes/serial --compare /tmp/scopes/cuda
```

The verifier reassembles every load in isolation on the uniform and
exported designs. For the one-update controls it differences all 32
design variables through the density filter, constructs the first MMA
reciprocal model, and solves its primal inequalities using SciPy SLSQP.
The native solver uses coordinate maximization of the dual. The active
worst-case control exercises all three inequalities. Reordering both loads
and bounds tests name resolution. Changing weights from 0.35/0.65 to
0.95/0.05 checks that named responses do not use them. A mixed control
takes maximum compliance, weighted signed projection and upper-only KS
stress. The named control with a tight magnitude limit also illustrates
that a feasible model step can violate the nonlinear response.

The checker uses a 2e−6 scaled response tolerance including VTU rounding,
a 2e−5 absolute first-step field tolerance and a 1e−5 normalized final
feasibility tolerance. It treats the two adverse controls separately.

## Backend checks and cost

[Serial checks](../docs/assets/data/elasticity-load-scopes-20261222/serial.json),
[CUDA checks](../docs/assets/data/elasticity-load-scopes-20261222/cuda.json),
[history differences](../docs/assets/data/elasticity-load-scopes-20261222/parity.json)
and the [complete run archive](../docs/assets/data/elasticity-load-scopes-20261222/runs.tar.gz)
cover nine completed cases plus one expected move rejection per backend.
Extract the archive and pass either subdirectory to the verifier. To
regenerate the figure with Matplotlib, run
`python3 benchmarks/plot_elasticity_load_scopes.py serial stress.png`.

Both backends record 1,352 solves over the completed cases. Independent
response differences stay below 2.54e−8 scaled. The largest first-step
field error is 4.95e−8. The active worst-case model has all three residuals
within 2e−14 of zero. Reordering and reweighting leave the respective
control fields unchanged. All nine backend pairs have identical exported
VTU densities. The strict history test in `tests/check_backend_parity.py`
fails for two pairs. It first flags the named run's design change at
update 43 and the adverse run's displacement residual at update 38.
The largest scaled difference across the recorded comparison columns
is 1.70e−10. Exact trajectory parity remains open.

| Run | Serial wall time | CUDA wall time | Serial / CUDA peak RSS in KiB |
| --- | ---: | ---: | ---: |
| Worst-case limits | 4.89 s | 138.89 s | 68,016 / 289,884 |
| Named limits | 1.05 s | 19.15 s | 67,876 / 290,288 |

The CUDA worst-case run spends 137.98 seconds in the MMA update. On these
32-variable problems the host controls a small dual solve with many
device reductions. State and adjoint solves use host sparse direct
factorization on both backends. These are single-run measurements. Neither
mesh refinement nor optimizer convergence follows from this comparison.
