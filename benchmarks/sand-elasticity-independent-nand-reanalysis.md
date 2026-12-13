# Stage 6.B.2: independent NAND reanalysis of the elasticity SAND design

The converged 8×4 Q1 plane-strain SAND cantilever design was reanalyzed at fixed physical density through the deal.II assembled NAND state solver. This uses the normal density-dependent finite-element assembly and a SparseDirectUMFPACK state solve, separate from the structured SAND operator and its full-space displacement variables.

| Quantity | SAND | Fixed-density NAND |
| --- | ---: | ---: |
| Compliance | 5.8319997935858501 | 5.8319997935855978 |
| Difference | — | 2.52e−13 absolute; 4.33e−14 relative |
| State DoFs | 90 | 90 |
| Relative free residual | 3.52e−15 SAND PDE residual (infinity norm) | 0.0 recomputed on free rows |
| Solver-reported relative true residual | — | 3.25e−14 |
| Design volume fraction | 0.39999999999978331 | same fixed field |

The full case rerun, including optimization and NAND reanalysis, took 6.55 s and peaked at 66,976 KiB under a 1 GiB virtual-memory cap. The reanalysis matches the SAND compliance to roundoff and independently solves the state equation for the optimized density. It verifies this response on the same coarse discrete problem; it is not a mesh-refinement result, a derivative check, or evidence of scale qualification. Multiple initial designs and the SAND Jacobian directional/transpose checks remain open.

The case can be rerun with:

```sh
python3 tools/topd2.py run cases/sand-sqp-elasticity-2d-8x4.json \
  --executable build/repo-serial/topd2 \
  --output-dir results/sand-sqp-elasticity-2d-8x4-nand-reference
```

Archived inputs and outputs are in [`docs/assets/data/sand-elasticity-sqp-8x4/serial/`](../docs/assets/data/sand-elasticity-sqp-8x4/serial/), including the [independent NAND record](../docs/assets/data/sand-elasticity-sqp-8x4/serial/independent-nand-reanalysis.json) and [NAND solve trace](../docs/assets/data/sand-elasticity-sqp-8x4/serial/linear-solves.csv).
