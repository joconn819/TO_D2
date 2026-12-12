# KS maximum-temperature response

**Status:** implemented and checked on small generated 2D and 3D heat problems. The L-shaped application case remains unqualified.

## Response definition

For the selected region's included quadrature samples (T_q) with integration weights (w_q=JxW_q), the implementation evaluates

\[
T_{KS}=T_{sample,max}+\frac{1}{\rho}
\log\!\left(\frac{\sum_q w_q\exp(\rho(T_q-T_{sample,max}))}{\min_q w_q}\right),
\]

where `ks_parameter` is the positive finite parameter \(\rho\). The minimum-weight divisor makes this value an upper bound on the maximum among the included quadrature samples. The derivative uses the normalized exponential weights to form the response right-hand side, followed by the existing adjoint sensitivity path.

The guarantee applies only to quadrature points that lie inside the named region. It is not a bound on the exact continuous temperature field. A region that contains no quadrature samples is rejected. Results therefore depend on mesh, quadrature, region bounds, and `ks_parameter`; a refined independent reference is still required for academic use.

## Supported path

- Heat MMA/NAND response constraints, with one single-load thermal-compliance objective and one named temperature upper bound.
- Two and three dimensions; region bounds are dimension-specific.
- Assembled or iterative heat state solves flow through the same response and adjoint implementation. The integration checks below exercise the direct constrained path; broader solver-path comparison remains open.
- Case files require `type: "ks_maximum_temperature"` and a positive finite `ks_parameter`. The case validator limits this response constraint to heat MMA/NAND. SAND and multi-load response constraints remain unsupported.
- Imported Gmsh heat cases can describe the constraint; the current L-shaped active-cap experiment has not passed the optimizer feasibility gate.

## Verification

The checked-in C++ tests exercise both `Kokkos::Serial` and `Kokkos::Cuda` design backends:

- 2D centered finite differences check the KS response sensitivity on an 8×4 generated heat mesh, with relative error at most `3e-5`.
- 3D centered finite differences check the KS response sensitivity on a 4×3×2 mesh, with relative error at most `4e-5`.
- 2D and 3D MMA inequality cases start above their selected KS caps, reduce the response residual to the existing `2e-3` / `3e-3` gates, and finish at volume fraction 0.4 within `2e-3`.
- KS as an objective reduces the response while preserving the target volume in the 2D and 3D smoke tests.
- Case-config tests cover valid 2D, 3D, and imported-Gmsh schemas, positive-finite parameter validation, unsupported optimizer/formulation combinations, and CLI forwarding.
- The constrained-MMA Serial/CUDA test includes an active inequality with an objective gradient of magnitude `1e30`. It verifies objective-gradient normalization without changing the feasible primal update.

Commands used:

```sh
python3 -m unittest tests.test_case_config
ctest --test-dir build/repo-cuda-nvcc-regression-final \
  -R '^heat_optimization_(serial|cuda)$' --output-on-failure -j1
ctest --test-dir build/backend-smoke-cuda \
  -R '^heat_3d_(serial|cuda)$' --output-on-failure -j1
ctest --test-dir build/backend-smoke-cuda \
  -R '^mma_constraints_(serial|cuda)$' --output-on-failure -j1
```

All listed tests pass. The Python suite ran 159 tests.

## L-shaped application status

The source paper describes a 1 m L-shaped domain, a 100 W/m² lower-right heat flux, a 30% volume target, and a 10 K maximum-temperature limit in a central region, but leaves the exact region and other numerical details incomplete. The local response interface is now available, but no central-region/cap choice is represented as a reproduction.

Small case probes exposed a practical integration gap: caps of 300–500 K were infeasible within the chosen MMA move bounds; a 1,000 K cap reached a dual-feasibility failure; a 10,000 K cap completed but was inactive and therefore did not validate constraint control. These attempts are not result cases. The L-shaped task remains open for a justified evaluation region and cap, feasibility-preserving constraint continuation or initialization, and an independent refined reference.

## Remaining work

1. Establish a central evaluation region from the literature or label its dimensions as an explicit internal adaptation.
2. Add a continuation or feasible initialization strategy so progressively tightened KS caps can be reached without claiming success from a loose inactive constraint.
3. Compare the KS estimate and derivative against independent quadrature sampling on refined meshes.
4. Recheck constraint feasibility, KKT residuals, and CPU/CUDA parity on the imported L-shaped case before publishing a constrained optimization result.
