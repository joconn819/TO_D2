# Archived scale coverage inventory

Inventory for roadmap task [2.A.1](https://joconn819.github.io/TO_D2/plan.html#task-2-a-1). This curated table tracks primary scale-gate baselines and the legacy failed 512×256 matrix-free probe. It is not an exhaustive listing of all 89 archived `scale-manifest.json` files; option probes are summarized separately in [C3](scale-option-probes-c3.md). “Output” is the requested cadence in each manifest. An iteration budget that ended exactly at its cap is classified as fixed-budget even when the old manifest status says only `collected` or `completed`; it is not evidence of convergence.

| Physics | Dim. | Grid | Operator | Linear solver | Output | Run ID | Updates / cap | Class | Optimization DOFs | Archive |
|---|---:|---:|---|---|---|---:|---:|---|---:|---|
| Elasticity | 2 | 512×256 | MatrixFree CPU | CGMG | normal | `elasticity-cantilever-512x256-matrixfree-mg-timed` | 20 / 20 | Fixed-budget | Not recorded | [manifest](../docs/assets/data/512x256-mg/timed/scale-manifest.json) |
| Elasticity | 2 | 512×256 | assembled | CGSSOR | normal | `elasticity-cantilever-512x256-assembled-ssor-20iter-03` | 20 / 20 | Fixed-budget | Not recorded | [manifest](../docs/assets/data/elasticity-cantilever-512x256-largecpu/assembled/scale-manifest.json) |
| Elasticity | 2 | 512×256 | assembled | CGSSOR | optimization only | `elasticity-cantilever-512x256-ssor-trace-2iter` | 2 / 2 | Fixed-budget probe (`iteration_limit`) | 263,682 | [manifest](../docs/assets/data/elasticity-cantilever-512x256-largecpu/assembled-ssor-trace-probe/scale-manifest.json) |
| Elasticity | 2 | 512×256 | matrix-free | CG-Jacobi | optimization only | `el2d512-mfree-probe-2iter-01` | Failed before requested 2 | **Failed solver convergence**; CG reached 1,500 linear iterations with residual 0.00814235 | Not recorded | [failure record](../docs/assets/data/elasticity-cantilever-512x256-largecpu/matrix-free/probe.json) |
| Elasticity | 3 | 64×32×32 | assembled | CGJacobi | normal | `el3d64-assembled-20iter-01` | 20 / 20 | Fixed-budget | Not recorded | [manifest](../docs/assets/data/elasticity-cantilever-64x32x32-largecpu/assembled/scale-manifest.json) |
| Elasticity | 3 | 64×32×32 | matrix-free | CGJacobi | normal | `largecpu-64x32x32-matrixfree-diagnostics-001` | 20 / 20 | Fixed-budget | Not recorded | [manifest](../docs/assets/data/elasticity-cantilever-64x32x32-largecpu/matrix-free/scale-manifest.json) |
| Elasticity | 3 | 64×32×32 | matrix-free | CGJacobi | normal | `largecpu-64x32x32-center-patch-20iter-001` | 20 / 20 | Fixed-budget | Not recorded | [manifest](../docs/assets/data/elasticity-cantilever-64x32x32-largecpu/scale-manifest.json) |
| Heat | 2 | 80×80 | matrix-free | CGJacobi | normal | `heat-center-sink-80x80-realization-cpu` | 20 / 20 | Fixed-budget | Not recorded | [manifest](../docs/assets/data/heat-center-sink-80x80-realization/scale-manifest.json) |
| Heat | 3 | 4×3×2 | matrix-free | CGJacobi | normal | `heat-mean-temperature-3d-smoke` | 3 / 3 | Fixed-budget smoke | Not recorded | [manifest](../docs/assets/data/heat-mean-temperature-3d/scale-manifest.json) |
| Heat | 3 | 40×40×40 | assembled | CGJacobi | normal | `heat3d40-assembled-serial-density-01` | 20 / 20 | Fixed-budget | Not recorded | [manifest](../docs/assets/data/heat-volume-to-sink-3d-40cubed/assembled/scale-manifest.json) |
| Heat | 3 | 40×40×40 | matrix-free | CGJacobi | optimization only | `heat3d40-mfree-serial-02` | 20 / 20 | Fixed-budget | Not recorded | [manifest](../docs/assets/data/heat-volume-to-sink-3d-40cubed/matrix-free/scale-manifest.json) |
| Heat | 3 | 40×40×40 | matrix-free | CGJacobi | normal | `heat-40cubed-matrixfree-normal-output-20261210` | 20 / 20 | Fixed-budget | 68,921 | [manifest](../docs/assets/data/heat-volume-to-sink-3d-40cubed/matrix-free-normal-output/scale-manifest.json) |
| Elasticity | 2 | 120×40 | assembled | SparseDirectUMFPACK | optimization only | `mbb-reference-120x40-v1` | 386 / 500 | **Converged** (`change_tolerance`) | 9,922 | [manifest](../docs/assets/data/mbb-reference-120x40/scale-manifest.json) |

## Missing coverage and audit findings

- **Large 2D heat:** no 512×256 heat run is archived. Both assembled and matrix-free iterative variants remain to be run; this is roadmap task 2.A.6.
- **Matched large 2D elasticity comparison:** the archived 512×256 assembled CGSSOR and native MatrixFree CGMG runs each used a 20-update cap, but do not yet form a frozen matched pair with all settings and output conditions aligned. Task 2.A.2 establishes that protocol before a new comparison.
- **Successful 512×256 matrix-free Jacobi:** absent. The legacy CG-Jacobi probe failed its linear solve cap; it must not be presented as an optimization result.
- **Large GPU/device-resident scaling:** none of the 11 scale manifests describes a CUDA backend; all are Serial. This inventory is scale-run evidence, not a claim that smaller CUDA integration tests do not exist.
- **Convergence evidence:** one converged scale-manifest run (120×40 MBB, direct UMFPACK); the remaining ten manifests ended at an outer-iteration cap. The 3×2×4 heat case is only a smoke-scale fixed-budget run.
- **Manifest quality:** the initial audit found none of the 11 legacy manifests validated against the then-checked-in Draft 2020-12 schema. Task 2.A.3 extended the schema with optional refinement/discretization metadata and `preconditioner_apply_seconds`; 2 of 11 legacy manifests now validate, while 9 still fail, principally because required fields such as `measurements.optimization_dofs` were never recorded. The new 512×256 probe manifests validate against the updated schema. This inventory reports absent measurements as “Not recorded”; it does not infer optimization DOFs from cells.
- **Backend meaning:** `matrix_free` or `matrix_free_cpu` identifies the finite-element operator path, not GPU execution. Recorded backend is Serial throughout this scale archive.
- **3D output-mode holes:** 64×32×32 elasticity has normal-output runs only. 40³ heat now has both normal-output and optimization-only matrix-free runs; their matched histories, solver counts, and responses are documented in [the output-cadence report](heat-40cubed-output-cadence.md). An assembled optimization-only mirror remains absent.

## Next step

Proceed to [2.A.2](https://joconn819.github.io/TO_D2/plan.html#task-2-a-2): freeze matched 512×256 assembled CG-SSOR and native MatrixFree CGMG settings, including thread count, tolerances, update budget, and output. Then run the bounded probe before scheduling longer runs.
