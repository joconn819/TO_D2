# Plane-strain elasticity SAND_SQP · 8×4 diagnostic

This Q1 plane-strain case is the first small elasticity use of SAND_SQP. The full-space problem has 32 density variables, 90 displacement variables, and 90 PDE equalities. Compliance falls from 20.769925 to 9.051230 and the final volume is 0.398946 against a 0.40 target.

The run stopped after 89 updates because the line search failed. The final projected stationarity is 5.53×10⁶, so the optimizer did not converge. A diagnostic found the QP direction requested −0.00469 at design index 8, which was already at the 0.001 minimum-density bound. The PDE equality residual is 1.57×10⁻¹⁵. An independent NAND state reanalysis is unavailable for this elasticity path; the small equality residual is not a cross-formulation response check.

The Serial run used one thread, a 1 GiB virtual-memory limit, and a 120 s wall limit. GNU `time -v` measured 64,340 KiB peak RSS and 0.72 s elapsed. A repeat after the active-tolerance change reported identical result metrics. See `serial/` for the input, resolved case, density, history, optimizer diagnostics, timing, GNU time log, and resource record.
