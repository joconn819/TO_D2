# 145×129 cut-elasticity resolution check

This fixed-density study increases the sampled ellipse background from 129×113 to 145×129 (18,705 nodal samples). The three ellipses use the same bounds `[-1.2,1.2]×[-1.1,1.1]`, semi-axes `(0.72,0.48)`, and centers:

- p0: `(0.08,-0.06)`
- p1: `(0.093125,-0.05214285714285715)`
- p2: `(0.10625,-0.04035714285714285)`

The nodal level set is `sqrt(((x-cx)/0.72)^2+((y-cy)/0.48)^2)-1`. This reproduces the normalized ellipse level sets used at 129×113 to floating-point precision. Each placement compares three cases: no ghost penalty with SSOR `ω=1.8`, the prior setting `γ=0.5, ω=1.6`, and the tuned setting `γ=0.625, ω=1.8`. Each setting has five repeated fixed-density solves. The cases explicitly set `solver_options.maximum_iterations=10000` and `relative_tolerance=1e−12`, matching the controls used in the measurements. Direct UMFPACK is not available at this node count under the current 10,000-node direct-solve guard.

- `cases/`: nine replayable cases.
- `levelsets/`: the three 145×129 sampled ellipses.
- `results.json`: median and worst-case summaries by placement and setting.
- `five-repeat-results.json`: all 45 measured runs.

The model stays below its 12,000-DoF cap (8,126–8,162 DoFs). The tuned setting takes 52 iterations at all three placements, compared with 63 for the prior setting and 485–1,374 without ghost penalty. Five-repeat median solve times are 14.41–14.73 ms, versus 17.36–17.48 ms for the prior setting and 132.24–377.79 ms without penalty. No intersected cell has empty interface quadrature; maximum normalized algebraic residual is `1.30e−11`. Minimum quadrature cut fractions range from `9.85e−6` to `9.87e−4`, so this grid does not reproduce the most severe 129×113 cut fraction. This is a higher-resolution fixed-density state-solve confirmation, not a worst-cut guarantee, optimization result, or SAND KKT preconditioner qualification.

Replay from the repository root:

```sh
python3 tools/topd2.py validate docs/assets/data/implicit-elasticity-cut-preconditioning/resolution-145x129/cases/p0-tuned.json
python3 tools/topd2.py run docs/assets/data/implicit-elasticity-cut-preconditioning/resolution-145x129/cases/p0-tuned.json \
  --executable build/repo-serial/topd2 --backend serial \
  --output-dir /tmp/topd2-elasticity-145x129-p0-tuned
```
