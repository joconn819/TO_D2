# Elasticity SAND KS stress inequality pilot

A generated 8×4 Q1 plane-strain cantilever runs SAND_SQP with compliance, a
volume bound, and one quadrature-sampled KS maximum von Mises upper bound. The
stress constraint uses KS parameter 12, bound 1.75, and scale 1.75.

## BFGS magnitude-restart run

The stress-constrained solver now restarts its BFGS matrix to the initial
diagonal when its largest absolute entry exceeds `1e8`. The archived baseline
trace showed entries reaching `1.19e16` in the first 100 updates, while the
settled phase stayed below `2.32e6`. This threshold experiment reset the model
four times, at iterations 46, 50, 60, and 73.

| Measure | Restart run |
| --- | ---: |
| Compliance | 20.769925 → 9.870476 |
| Volume fraction | 0.399999999999714 (limit 0.4) |
| KS stress | 1.75000003494 (bound 1.75) |
| Normalized final stress residual | 1.997e−8 |
| PDE residual infinity norm | 1.60e−15 |
| Independent NAND stress relative gap | 3.30e−15 |
| Independent NAND compliance relative gap | 2.52e−15 |
| Updates / stop | 1,679 / `feasible_and_stationary` (2,000 cap) |
| Projected stationarity | 7.679e−7 (tolerance 1e−6) |
| Hessian magnitude resets | 4 (threshold 1e8) |
| Largest pre-reset BFGS entry | 1.809e9 |
| Full-space variables / equality rows | 122 / 90 |
| Maximum KKT dimension | 222 |
| Selected dense numeric payload estimate | 1,060,256 B |
| QP solves / QP time | 3,582 / 6.70 s |
| Equality Jacobians / state restoration | 0.703 s / 2.114 s |
| Optimization-call time | 10.77 s |

The earlier run used the same case, tolerances, and 2,000-update cap without
the magnitude restart. It reached compliance 9.664616 and volume 0.400000, but
stopped at the cap with stationarity 3.525e−3. It recorded 3,882 line-search
backtracks, 4,857 QP solves, a 14.13 s optimization call, and a 1.186e16 peak
BFGS entry. The restart run uses 24% fewer backtracks and 26% fewer QP solves,
and reaches the stationarity gate about 24% faster. Its final compliance is
2.13% higher, so the result supports improved KKT termination for this start,
not a claim of a better topology or global optimum. Multiple starts remain
necessary.

The independent assembled NAND state solve agrees with the final SAND stress
and compliance to near roundoff. The result is still a coarse single-load
integration case; it does not establish mesh convergence or general
constrained-SAND robustness. The contract remains 2D Q1 plane strain, SIMP,
identity density mapping, Serial assembled direct solve, one load, and at most
128 design cells/320 state DoFs per load and 768 combined variables.

Reproduce from the repository root with one thread and a 4 GiB memory cap:

```sh
OMP_NUM_THREADS=1 DEAL_II_NUM_THREADS=1 KOKKOS_NUM_THREADS=1 \
  python3 tests/run_with_memory_limit.py --memory-mib 4096 -- \
  python3 tools/topd2.py run cases/sand-sqp-elasticity-ks-stress-2d-8x4.json \
  --executable build/repo-serial/topd2 --backend serial \
  --output-dir /tmp/sand-sqp-elasticity-ks-stress-2d-8x4
```

The restart-run density, full per-iteration trace, resolved case, timing, and
preview are archived in
[`docs/assets/data/sand-elasticity-ks-stress-2d-8x4/serial/restart-1e8/`](../docs/assets/data/sand-elasticity-ks-stress-2d-8x4/serial/restart-1e8/).
The original no-restart baseline remains archived at
[`docs/assets/data/sand-elasticity-ks-stress-2d-8x4/serial/`](../docs/assets/data/sand-elasticity-ks-stress-2d-8x4/serial/).

An initial-design screen now tests two additional feasible 8×4 starts. The
x-striped start reaches the update cap close to stress feasibility but misses
stationarity; the y-striped start fails line search while stress-infeasible.
Only the uniform start passes the KKT gate so far. See the [multi-start
report](sand-elasticity-multistart.md) for the run traces and archived fields.
