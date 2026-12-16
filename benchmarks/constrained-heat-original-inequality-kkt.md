# Original-problem KKT estimates for constrained heat MMA

## Purpose

The constrained heat MMA path previously reported feasibility and response values but did not estimate stationarity for the original PDE-constrained problem. The new diagnostic fits nonnegative multipliers to the final objective and inequality gradients from the final PDE evaluation, then measures projected stationarity with the density box bounds. It does not use MMA subproblem multipliers.

## Current 2D and 3D smoke evidence

The 8-update mean-temperature constrained cases run on Kokkos Serial and CUDA design backends. Final primal and density-bound infeasibilities are zero in all four runs. The measured estimates are:

| Dimension | Backend | Primal infeasibility | Complementarity (raw / normalized) | Projected stationarity (raw / normalized) | Multiplier fit residual | Estimated multipliers (volume, response) |
| --- | --- | ---: | ---: | ---: | ---: | --- |
| 2D, 8×4 | Serial | 0 | 0.0123895 / 0.0156821 | 0.0247078 / 0.0312741 | 0.0312741 | (22.4123, 0.0412334) |
| 2D, 8×4 | CUDA | 0 | 0.0123895 / 0.0156821 | 0.0247078 / 0.0312741 | 0.0312741 | (22.4123, 0.0412334) |
| 3D, 4×3×2 | Serial | 0 | 0.0145508 / 0.0117001 | 0.110455 / 0.0888155 | 0.0888155 | (9.86412, 0) |
| 3D, 4×3×2 | CUDA | 0 | 0.0145508 / 0.0117001 | 0.110455 / 0.0888155 | 0.0888155 | (9.86412, 0) |
| 3D, 4×3×2 with 6 passive cells | Serial | 0 | 0.0187672 / 0.0223071 | 0.127269 / 0.151276 | 0.151276 | (5.98881, 0) |
| 3D, 4×3×2 with 6 passive cells | CUDA | 0 | 0.0187672 / 0.0223071 | 0.127269 / 0.151276 | 0.151276 | (5.98881, 0) |

The Serial/CUDA values agree to numerical precision. A new fixed-region case combines a 3D heat response inequality with six passive void cells; the remaining 18 active design variables give matching CPU/CUDA KKT estimates. Its response cap is deliberately feasible and inactive, so this is evidence for the passive-region volume-gradient normalization and index mapping, not active response-constraint handling. None meet the current 1e−4 estimated convergence threshold. The original unconstrained-region 3D result also has six lower-bound active variables and a zero fitted response multiplier; its nonzero stationarity residual is especially clear evidence that this is not a convergence result.

## Method and limits

For each final design, the response and volume inequalities use the convention `g(x) <= 0`. A small nonnegative least-squares problem fits their multipliers over free design variables. Bound-active directions are projected onto the feasible tangent cone. The objective-gradient scale is the maximum absolute component of the final objective gradient. The volume gradient is divided by active design-domain volume and target volume fraction, including passive-cell cases. Normalized complementarity scales the multiplier-residual product by `max(1, |multiplier|)`. The computation is linear in the number of design cells for a fixed, small number of constraints; the current helper accepts at most four inequalities.

This is an estimate based on the model's final discrete gradients. It does not establish an optimizer stop condition, mesh-independent optimality, or accuracy of the constraints' own derivative implementations. The next work is to add directional finite-difference checks for the normalized response gradients, test on a refined constrained heat mesh, and determine whether the residual decay supports a meaningful convergence threshold.

Focused CPU/CUDA case-output and backend-parity checks pass, including the six-passive-cell fixture. The KKT diagnostic now scales its complementarity by objective-gradient magnitude and normalizes the volume inequality gradient by active design-domain volume. See the [current roadmap](../PLAN.md) and [recent progress page](../docs/progress.html).

## Refined fixed-budget study

The 32×16 and 12³ cases use the original named hot-side region and bound,
with 120 updates. Both stop at the iteration limit. The 2D compliance is
2.3472494, final normalized response residual −0.506615, normalized
complementarity 2.02e−4 and normalized projected stationarity 0.010679.
The 3D compliance is 3.19488, response residual −0.259271, normalized
complementarity 8.98e−13 and normalized projected stationarity 3.63e−15.
The latter estimate is on a field with 1,012 lower and 708 upper bound
variables and eight free variables. The fitted response multiplier is zero
in both cases. Neither validates an active response bound or changes the
optimizer's stop reason.

The [study archive](../docs/assets/data/mean-heat-study-20261216/) contains
the cases' resolved settings, histories, fields and KKT estimates. The
focused heat optimization and 3D parity tests pass.
