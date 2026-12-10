# Full-domain MBB-style adaptation smoke case

## Definition

This is a candidate full-domain MBB-style elasticity problem, not a reproduction of a published benchmark. It uses a generated 3×1 plane-stress rectangle, a downward point load at the top-center node, a two-component pin at the bottom-left corner, and a vertical roller at the bottom-right corner. The center load requires an even number of horizontal subdivisions. Its supports and point load are explicit in the solver API; 3D use and solid realization are rejected because they are not implemented for this case.

The checked-in smoke case uses a 12×4 Q1 grid, full material, target volume 0.5, one OC update, and no realization. Its CPU Serial history falls from compliance 86.8427 to 67.7477 at volume 0.5. The CUDA-backend repeat produces a matching history within the existing backend parity tolerance; CPU and CUDA output checks pass. This is an integration check; the coarse one-update field is not a design-quality or convergence result.

## Verification

The independent solid-density reference solve has 130 displacement DoFs and three constrained DoFs. It reports positive finite compliance, the load at `(1.5, 1.0)` with vertical force −1, vertical support reaction +1, zero horizontal reaction to tolerance, and relative free residual below `1e-9`. The Serial regression test passes. The case-config test accepts an even-`nx` case and rejects odd `nx`; CLI validation and one-update case runs pass on CPU Serial and CUDA. The history-parity check passes. The [scale manifest](../docs/assets/data/mbb-full-adaptation-smoke/scale-manifest.json) records the CPU run, including its residual trace and resource use.

The classical half-domain MBB case is not a direct comparator for this full-domain setup until its force location, support conditions, symmetry interpretation, and plane-stress conventions are frozen against a cited reference. Broader mesh refinement, independent reference comparison, optimization convergence, realization, and 3D remain open.

## Artifacts

- Input: [`cases/mbb-full-center-load-adaptation-smoke.json`](../cases/mbb-full-center-load-adaptation-smoke.json)
- Solver and optimization interfaces: [`Models/Elasticity.hpp`](../Models/Elasticity.hpp)
- Regression: [`tests/test_elasticity_mbb.cc`](../tests/test_elasticity_mbb.cc)
- Archived run: [`docs/assets/data/mbb-full-adaptation-smoke/`](../docs/assets/data/mbb-full-adaptation-smoke/), including its scale manifest, one-update history, solver trace, and final density VTU.
