# Matched classical optimizer solid-quality screen

This Stage 8.F.2 screen reuses the 8×4 and 16×8 heat and elasticity
SLSQP and trust-constr designs from the [classical comparison](trust-region-cantilever.md)
and the matched native MMA designs. The geometry, physical filter radius
0.35, SIMP law, initial density and 0.4 volume bound match. Methods use
their own stopping rules, with 300 iterations maximum for these runs.

At thresholds 0.2, 0.3, 0.4, 0.5 and 0.6, the screen preserves a full
left support or sink strip and the loaded right-edge cells. It removes
isolated islands, rejects disconnected attachments and ambiguous boundary
contacts, and solves the retained full-material Q1 solid. The elastic
model is plane strain. Heat generation acts only in retained cells and
the right-edge flux is preserved. The changed heat input and material
model make solid and density compliance directly incomparable.

| Physics / grid | SLSQP at 0.5 | Trust-constr at 0.5 | MMA at 0.5 |
|---|---:|---:|---:|
| Heat 8×4 | Rejected | 5.092 / 0.531 | 7.013 / 0.594 |
| Heat 16×8 | 4.830 / 0.500 | Rejected | 4.467 / 0.469 |
| Elasticity 8×4 | Rejected | Rejected | Rejected |
| Elasticity 16×8 | Rejected | Rejected | Rejected |

Entries give solid compliance and volume fraction. All rejected primary
cases have disconnected attachments. At threshold 0.2 all six elastic
cases connect, with volume fractions 0.812–0.859. At 16×8 and threshold
0.4, the elastic solids retain 0.562–0.578 of the domain. The attachment
rule adds material and none of these results qualifies a 0.4 solid budget.
All accepted solves pass free residual and balance checks below 1e−8.
The sweep does not establish a method ranking or mesh convergence.

The [screen archive](../docs/assets/data/classical-solid-quality-20261224/)
contains the native cases and fields, all threshold results and provenance.
The classical design fields are in the linked
[original archive](../docs/assets/data/classical-nand-20261223/runs.tar.gz).
Run `python3 benchmarks/check_classical_solid_quality.py` and
`python3 tests/test_classical_solid_quality.py` with NumPy and SciPy.
To regenerate a native field, run its archived JSON case through
`tools/topd2.py run` with a Serial executable and `--no-realization`.
