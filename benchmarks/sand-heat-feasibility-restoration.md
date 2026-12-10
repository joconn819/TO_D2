# SAND heat feasibility restoration screen

This small CPU Serial screen evaluates a nonlinear-feasibility restoration step in the bounded 2D Q1 heat SAND_SQP pilot. The reproducible 100-update input is [`cases/sand-sqp-heat-2d-100iter.json`](../cases/sand-sqp-heat-2d-100iter.json); the 20-update test input remains [`cases/sand-sqp-heat-2d.json`](../cases/sand-sqp-heat-2d.json).

## Method

After the SQP line search proposes a trial point, the heat adapter projects a design step back to the volume boundary when needed and corrects the temperature using the state Jacobian. For this affine heat state equation at fixed density, this removes the trial PDE residual to roundoff. A trust-region check applies to the corrected full-space step. The current implementation assembles a dense state Jacobian from Jacobian-vector actions and solves it with a small dense elimination routine; the pilot remains capped at 128 design cells.

## CPU Serial result

| Quantity | 20-update smoke | 100-update screen |
| --- | ---: | ---: |
| Mesh | 8×4 | 8×4 |
| Compliance | 55.1660 → 48.1225 | 55.1660 → 24.0830 |
| Volume fraction | 0.399830 | 0.399199 |
| PDE residual infinity norm | 1.42e-15 | 6.11e-16 |
| Independent NAND state gap | 6.39e-14 | 2.13e-14 |
| Projected stationarity | 40.77 | 41.41 |
| Stop reason | iteration limit | iteration limit |

Both runs keep the volume bound and independently reanalyze to essentially the same state. The stronger feasibility result does not establish KKT convergence: projected stationarity remains large, the objective continues to change, and these runs stop at their iteration limits. SAND remains experimental. The dense state restoration, small mesh, single heat response, and Serial-only case are explicit scope limits.

## Validation

`dense_equality_sqp`, `sand_sqp_heat_case_run_serial`, and `sand_sqp_heat_case_outputs_serial` pass in `build/repo-serial`. The 100-update case completed with one CPU thread under an 8 GiB process virtual-memory cap. CUDA SAND optimization is not enabled by this adapter; CUDA build/operator checks do not imply CUDA execution of this pilot.
