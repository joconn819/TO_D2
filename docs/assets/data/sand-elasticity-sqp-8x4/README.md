# Plane-strain elasticity SAND_SQP · 8×4 diagnostic

This Q1 plane-strain case is the first small elasticity use of SAND_SQP. The full-space problem has 32 density variables, 90 displacement variables, and 90 PDE equalities. Compliance falls from 20.769925 to 5.832000 and the final volume is 0.400000 against a 0.40 target.

The run stopped as feasible and stationary after 225 updates of a 1,000-update budget. Projected stationarity is 8.45×10⁻⁷ and the PDE equality residual is 3.52×10⁻¹⁵; two identity-Hessian resets were recorded. An independent NAND state reanalysis is unavailable for this elasticity path, so the small residual and stationarity do not provide a cross-formulation response check.

The Serial run used a 1 GiB virtual-memory limit. GNU `time -v` measured 64,996 KiB peak RSS and 6.58 s elapsed. This is a converged optimizer result on a very coarse mesh, not a mesh-scale qualification or an independent NAND comparison. See `serial/` for the input, resolved case, density, history, optimizer diagnostics, timing, GNU time log, and resource record.
