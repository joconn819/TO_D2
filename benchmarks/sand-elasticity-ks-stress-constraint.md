# Elasticity SAND KS stress inequality pilot

A generated 8×4 Q1 plane-strain cantilever now runs SAND_SQP with compliance, the volume limit, and one quadrature-sampled KS maximum von Mises upper bound. The stress constraint uses KS parameter 12, bound 1.75, and scale 1.75. Its full-space state and explicit density partials come from `ElasticitySANDOperator2D::evaluate_ks_maximum_von_mises`.

| Measure | Result |
| --- | ---: |
| Compliance | 20.769925 → 12.726734 |
| Volume fraction | 0.399271 (limit 0.4) |
| KS stress | 1.706337 → 1.746457 (bound 1.75) |
| Normalized final stress residual | −2.02e−3 |
| PDE residual infinity norm | 1.17e−15 |
| Independent NAND stress relative gap | 4.32e−15 |
| Updates / stop | 69 / `line_search_failed` |
| Projected stationarity | 0.999985 |

Per-iteration trace instrumentation exposed repeated insertion of predicted inequality rows. The active-set loop now rejects a response row already present, and the pilot records no more than two active response rows (volume and stress). The run satisfies both bounds and its final stress agrees with a separate assembled NAND state solve. It still does not satisfy the stationarity gate. The final QP uses regularization 5.20e4, proposes a norm-440.9 step, and the last line-search fraction falls to 1.86e−9, so this remains constraint-path integration evidence rather than a converged stress-constrained SAND design. The narrow case contract remains 2D Q1 plane-strain, SIMP, identity density mapping, Serial assembled direct solve, one load, and at most 32 design cells/128 state DoFs. Multi-load support and successful constrained-SAND stationarity remain open.

The focused CTest pair is `sand_sqp_elasticity_ks_stress_case_run_serial` and `sand_sqp_elasticity_ks_stress_case_outputs_serial`.
