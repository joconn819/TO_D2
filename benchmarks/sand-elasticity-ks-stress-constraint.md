# Elasticity SAND KS stress inequality pilot

A generated 8×4 Q1 plane-strain cantilever now runs SAND_SQP with compliance, the volume limit, and one quadrature-sampled KS maximum von Mises upper bound. The stress constraint uses KS parameter 12, bound 1.75, and scale 1.75. Its full-space state and explicit density partials come from `ElasticitySANDOperator2D::evaluate_ks_maximum_von_mises`.

| Measure | Result |
| --- | ---: |
| Compliance | 20.769925 → 12.721586 |
| Volume fraction | 0.399327 (limit 0.4) |
| KS stress | 1.706337 → 1.745866 (bound 1.75) |
| Normalized final stress residual | −2.36e−3 |
| PDE residual infinity norm | 1.27e−15 |
| Independent NAND stress relative gap | 9.03e−15 |
| Updates / stop | 68 / `line_search_failed` |
| Projected stationarity | 0.999984 |

The run satisfies the volume and stress bounds and its final stress agrees with a separate assembled NAND state solve. It does not satisfy the stationarity gate, so this is constraint-path integration evidence rather than a converged stress-constrained SAND design. The narrow case contract remains 2D Q1 plane-strain, SIMP, identity density mapping, Serial assembled direct solve, one load, and at most 32 design cells/128 state DoFs. Multi-load support and successful constrained-SAND stationarity remain open.

The focused CTest pair is `sand_sqp_elasticity_ks_stress_case_run_serial` and `sand_sqp_elasticity_ks_stress_case_outputs_serial`.
