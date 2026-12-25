# Fixed two-field SIMP OC line search

The opt-in `optimization.oc_line_search` also accepts two-field density
filtering for generated 2D single-load cantilever compliance and heat
compliance. Projection, continuation, regularization, response constraints,
regions and checkpointing retain their existing restrictions. The default
remains off. For the unprojected mapping, physical density is a linear
normalized filter of the design. Interpolation between a feasible design and
the volume-constrained OC proposal preserves the linear volume bound, so the
nonlinear projection correction is skipped. The transpose filter supplies
the objective and volume derivatives.

The Armijo test uses the actual compliance and the design-gradient slope.
A change-tolerance stop additionally requires the fitted projected KKT
stationarity and complementarity checks and volume feasibility. The
independent checker reassembles the PDE, differentiates the filter and
searches the piecewise-quadratic multiplier fit. The search can stop on its
20-backtrack limit.

## Bounded results

Both Serial and CUDA use SIMP p=3, volume 0.4, and a 0.01 change and
stationarity tolerance. The 120-update screens are independent new cases.
All search histories are monotone within numerical tolerance.

| Case | Updates | Compliance | Projected stationarity | Last change | Stop |
| --- | ---: | ---: | ---: | ---: | --- |
| Elasticity 32×16 | 62 | 3.497211 | 0.009716 | 0.007484 | Change and KKT |
| Heat 16×16 | 104 | 1.911056 | 0.008943 | 0.009735 | Change and KKT |
| Elasticity 80×40 | 120 | 3.541671 | 0.014020 | 0.031045 | Iteration limit |
| Heat 80×80 | 120 | 2.121465 | 0.004809 | 0.024346 | Iteration limit |

The two medium searches accept the full OC proposal at every update.
They match the fixed-step histories within numerical precision and remain
change-limited. The heat stationarity estimate alone does not satisfy the
combined stopping rule. No stopped run was extended. These screens do not
qualify the canonical 512×256 cases or the other material and optimizer
combinations.

Independent reassembly agrees within 6e−12 relative. The maximum raw-design
Serial/CUDA difference across the four searches is 4e−10. State residuals
and accepted objective histories pass the checker.

[Serial audits](../docs/assets/data/two-field-oc-20261224/serial/audits.json)
· [CUDA audits](../docs/assets/data/two-field-oc-20261224/cuda/audits.json)
· [Backend comparison](../docs/assets/data/two-field-oc-20261224/parity.json)

To reproduce under the repository memory cap, run the named case with
`tools/topd2.py run` on each backend and invoke
`benchmarks/check_two_field_oc.py` with the output directory, `--case`
and `--output`. The archive includes resolved inputs, design fields,
histories and solve traces for both fixed and safeguarded runs.
