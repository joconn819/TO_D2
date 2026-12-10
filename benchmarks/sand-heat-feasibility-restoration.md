# Matched SAND/NAND heat pilot verification

This small CPU Serial screen verifies the bounded 2D Q1 heat SAND_SQP pilot against a matched NAND OC run and documents feasibility-restoration and active-bound fixes. Reproducible inputs are [`cases/sand-sqp-heat-2d-2000iter.json`](../cases/sand-sqp-heat-2d-2000iter.json) and [`cases/nand-heat-oc-sand-reference-2d.json`](../cases/nand-heat-oc-sand-reference-2d.json). Both use the same 8×4 mesh, source, sink, conductivity, SIMP p=3 material law, identity design mapping, and 0.4 volume target.

## Method

After the SQP line search proposes a trial point, the heat adapter projects a design step back to the volume boundary when needed and corrects the temperature using the state Jacobian. For this affine heat state equation at fixed density, this removes the trial PDE residual to roundoff. A trust-region check applies to the corrected full-space step. The current implementation assembles a dense state Jacobian from Jacobian-vector actions and solves it with a small dense elimination routine; the pilot remains capped at 128 design cells.

## CPU Serial result

| Quantity | SAND_SQP | NAND OC |
| --- | ---: | ---: |
| Mesh and optimization DoFs | 8×4; 77 | 8×4; 45 |
| Initial compliance | 55.1660 | 55.1660 |
| Final compliance | 10.1130 | 11.1830 |
| Volume fraction | 0.400000 | 0.400000 |
| Iterations and stop | 507; `feasible_and_stationary` | 35; `change_tolerance` |
| Final SAND PDE residual infinity norm | 7.49e-16 | — |
| Maximum NAND relative true residual | — | 1.58e-14 |
| Independent NAND state gap | 5.33e-15 | NAND state solve |
| Projected stationarity | 1.27e-7 | not reported by OC |
| Wall time / peak RSS | 2.26 s / 65,008 KiB | 0.26 s / 64,232 KiB |

The SAND run also reports 581 state-restoration calls, 347 trust-region-capped steps, and 74 line-search backtracks. The last accepted full-space step has norm 7.49e-7, and the KKT stationarity meets the configured 1e-6 tolerance. The bound-active-set duplicate fix and exact enforcement of active simple bounds prevent zero-length line-search steps caused by regularized duplicate bound rows.

## Dense optimizer cost instrumentation

The same converged SAND run now records optimizer-system dimensions and separates major dense costs from the initial and final NAND analyses. It used 77 full-space variables (32 densities and 45 temperatures), 45 PDE equality rows, and a maximum observed KKT dimension of 140. Across 507 accepted updates it assembled equality Jacobians for 0.445 s, solved 1,966 active-set QP systems for 0.750 s total, and spent 0.257 s in 581 affine state-restoration solves. The selected dense numeric arrays—the BFGS Hessian, equality Jacobian, active-constraint matrix, two KKT work matrices at the largest observed dimension, and state-restoration Jacobian—sum to an estimated 443,760 bytes (0.423 MiB). This excludes the inequality Jacobian, vector arrays, and `DenseMatrix` row/vector allocator overhead. These single-run timings are instrumentation evidence, not a performance ranking.

## Second-mesh fixed-budget cost probe

A reproducible 8×8 case doubles the design-cell count while remaining below the 128-cell cap. Its five-update budget ended at the iteration limit with stationarity 1.75e3, so it is a cost probe, not a converged design. PDE residual was 1.75e-15 and the independent NAND state gap was 2.49e-13.

| Quantity | 8×4 converged run | 8×8 fixed-budget probe |
| --- | ---: | ---: |
| Design cells / state DoFs | 32 / 45 | 64 / 81 |
| Full-space variables / equality rows | 77 / 45 | 145 / 81 |
| Maximum observed KKT dimension | 140 | 227 |
| Selected dense-matrix payload estimate | 443,760 B | 1,234,232 B |
| Equality-Jacobian time | 0.445 s | 0.0146 s |
| QP solve time / calls | 0.750 s / 1,966 | 0.0133 s / 6 |
| Feasibility-restoration time / calls | 0.257 s / 581 | 0.0068 s / 5 |
| Stop | Stationary at update 507 | Five-update budget exhausted |
| Wall time / peak RSS | 2.26 s / 65,008 KiB | 0.23 s / 64,556 KiB |

The run budgets and SQP active-set work differ, so timings and RSS are not a scaling comparison. The two probes establish that the case and diagnostics operate at 64 design cells; larger sizes, convergence, repeated runs, allocator overhead, and sparse/matrix-free optimizer systems remain unmeasured. The selected matrix-payload estimate excludes the inequality Jacobian, vector arrays, and `DenseMatrix` allocator overhead. Reproduce the 8×8 probe with [`cases/sand-sqp-heat-8x8-cost-probe.json`](../cases/sand-sqp-heat-8x8-cost-probe.json); its input and output records are archived in [`docs/assets/data/sand-heat-sand-sqp-cost-scaling-8x8/`](../docs/assets/data/sand-heat-sand-sqp-cost-scaling-8x8/).

These runs verify a narrow matched heat integration, not an optimizer ranking: the methods use different stopping criteria, and the mesh is only 8×4. The SAND result is independently reanalyzed by the NAND heat solver; the maximum state gap is 5.33e-15. The lower SAND compliance is an observed result for this case and is not a general superiority claim. SAND remains limited to a dense, Serial-only 2D heat adapter capped at 128 design cells; elasticity, 3D, broader responses and constraints, and scale qualification remain open.

## Validation

`dense_equality_sqp`, the converged 8×4 SAND run/check, and the 8×8 cost-probe run/check pass in `build/repo-serial` under an 8 GiB address-space cap. The 8×8 cost probe and its checker also pass in `build/repo-cuda-host`, where the case itself selects the Serial backend. The geometry-only `sampled_level_set2d` unit passes in both build trees. The Armijo condition uses the actual corrected step, which already includes the line-search fraction. CUDA SAND optimization is not enabled by this adapter; a CUDA-enabled build or Serial-selected cost probe does not imply CUDA execution of SAND.
