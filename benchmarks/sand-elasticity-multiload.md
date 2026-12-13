# Elasticity SAND weighted multi-load case

The bounded 2D Q1 plane-strain elasticity SAND_SQP path now optimizes named
load cases with one shared density field and one independent displacement
state/PDE block per case. This 8×4 case assigns equal weight to upper-edge and
lower-edge traction patches. The objective is the normalized weighted sum
`sum(weight_i * f_i^T u_i)`; positive weights must sum to one.

| Measure | Serial result |
| --- | ---: |
| Compliance objective | 21.071197 → 7.071873 |
| Volume fraction | 0.4000000000000034 (limit 0.4) |
| Stop | Feasible and stationary · 232 updates |
| Projected stationarity | 2.7432e−7 (target 1e−6) |
| Per-load PDE residual infinity norms | 1.62e−15 · 1.12e−15 |
| Per-load SAND / independent NAND compliance | upper: 7.299723403360584 / 7.299723403360599; lower: 6.844023124789730 / 6.844023124789803 |
| Per-load relative compliance gaps | 2.07e−15 · 1.06e−14 |
| Weighted NAND / SAND objective gap | 6.28e−15 relative |
| Full-space variables / equality rows | 212 / 180 |
| Maximum KKT dimension | 403 |
| Selected dense numeric payload estimate | 3,392,976 B |
| QP solves / QP time | 588 / 7.01 s |
| Equality Jacobians / state restoration | 0.203 s / 0.153 s |
| Optimization-call time | 7.66 s |

Each final SAND state is independently solved by the assembled deal.II/NAND
path on the same density and load. Both individual responses and their weighted
aggregate agree to near roundoff. This verifies the new multi-state optimizer
and reanalysis flow on one coarse case; it does not establish mesh convergence,
multiple-start robustness, or broader scale qualification. Each state remains
capped at 320 DoFs per load; the dense decision vector remains capped at 768 variables.
Multi-load KS stress aggregation is unsupported until its response semantics
are defined.

Reproduce from the repository root with one thread and a 4 GiB memory cap:

```sh
OMP_NUM_THREADS=1 DEAL_II_NUM_THREADS=1 KOKKOS_NUM_THREADS=1 \
  python3 tests/run_with_memory_limit.py --memory-mib 4096 -- \
  python3 tools/topd2.py run cases/sand-sqp-elasticity-two-load-2d-8x4.json \
  --executable build/repo-serial/topd2 --backend serial \
  --output-dir /tmp/sand-sqp-elasticity-two-load-2d-8x4
```

The final density, history, resolved settings, per-iteration optimizer trace,
timing, and density preview are archived in
[`docs/assets/data/sand-elasticity-two-load-2d-8x4/serial/`](../docs/assets/data/sand-elasticity-two-load-2d-8x4/serial/).

The two-load case also reaches feasible-and-stationary stops from x-striped
and y-striped initial density fields. Their final weighted compliances are
6.806268 and 6.969353, and independent per-load NAND response gaps are below
2.90e−14 relative. See the [initial-design screen](sand-elasticity-multistart.md)
for the full comparison and artifacts.
