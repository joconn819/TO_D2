# Projected RAMP line-search pilot

This bounded 2D pilot investigates the move-limited histories in
[Stage 2.C.3](c3-gate-audit.md). It uses robust projection with beta 8,
eroded and dilated thresholds 0.6 and 0.4, and RAMP q=2.4. It isolates
the projected material map without phase-field regularization. The grids
are 16×16 heat and 32×16 elasticity, with uniform once-refined Q1 analysis.
The native transfer evaluator receives the cube-root equivalent RAMP
stiffness. Its filter is the identity and the design filter and projection
chain rule are applied externally. The lower stiffness is 0.001.

The line search interpolates an OC proposal, corrects the nonlinear
dilated volume by a bounded scalar shift, and accepts only an Armijo
decrease in the eroded compliance. The budget is 240 state evaluations
per fixture, including backtracking. Finite differences check the objective
and volume derivatives. The stationarity diagnostic projects onto the
linearized volume constraint using the initial compliance as objective scale.
The stop requires both maximum change and projected residual below 0.01.

| Fixture | Method | Evaluations | Final compliance | Last max change | Projected residual | Stop |
| --- | --- | ---: | ---: | ---: | ---: | --- |
| Heat | OC | 240 | 1.838397 | 0.05422 | 7.93e−5 | Budget |
| Heat | Line search | 240 | 2.139959 | 0.02221 | 1.53e−4 | Budget |
| Elasticity | OC | 240 | 125.273965 | 0.10000 | 1.67e−5 | Budget |
| Elasticity | Line search | 51 | 125.268952 | 0.00381 | 7.80e−6 | Both gates |

The fixed OC elasticity history exhibits a two-cycle. The line search
eliminates objective increases in these pilots. Heat remains unqualified
and has a worse final objective within the budget. Independent SciPy Q1
reassembly agrees with the saved responses within 9e−12 relative.
This pilot does not qualify the canonical large cases or the complete
phase-field stack. The [native heat implementation](native-oc-line-search.md) now offers an opt-in safeguard.

[Saved designs and histories](../docs/assets/data/projected-ramp-oc-20261224/results.json)
· [Independent reanalysis](../docs/assets/data/projected-ramp-oc-20261224/audit.json)

```sh
ulimit -v 4194304
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 DEAL_II_NUM_THREADS=1
PY=build/reference-venv/bin/python
EXE=build/repo-serial/projection-bin/topd2
$PY benchmarks/projected_ramp_oc.py --mode fixed --executable "$EXE" --output /tmp/fixed.json
$PY benchmarks/projected_ramp_oc.py --mode line-search --executable "$EXE" --output /tmp/line-search.json
$PY benchmarks/check_projected_ramp_oc.py /tmp/line-search.json --output /tmp/audit.json
```
