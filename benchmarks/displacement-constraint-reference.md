# Independent reference for the 2D displacement constrained cantilever

## Scope

This is an independent NumPy/SciPy Q1 plane strain analysis of the 16×8
cantilever in `cases/elasticity-displacement-constraint-2d.json`. It checks the
initial uniform density and the final density after 12 CPU Serial updates. The
case uses a centered 20% vertical traction patch on the right boundary, a
compliance objective, and a downward displacement projection at normalized
point `(0.8, 0.5)`. The 306 displacement DOFs and 128 cell densities are small
verification data, not a literature reproduction or convergence study.

## Exact patch integration

The boundary integrator now clips each boundary face to the physical patch
interval `[0.4, 0.6]` and integrates the Q1 face shape functions on that
intersection. The resultant vertical load is −0.2, including when the patch
cuts through cell rows. The same integration is used by the optimization
state/adjoint assembly and solid reanalysis.

| Field | Application compliance | Independent compliance | Application projection | Independent projection | Applied vertical force |
|---|---:|---:|---:|---:|---:|
| Initial uniform ρ=0.4 | 21.271594823617 | 21.271594823613 | 75.425344984061 | 75.425344984047 | −0.2 |
| Final, 12 updates | 8.282073739140 | 8.282073570195 | 29.661890547992 | 29.661889710212 | −0.2 |

The independent sparse solve has relative free residuals of `1.85e−14` and
`1.11e−14`; vertical force imbalance is below `6.3e−14`. Application and
independent initial responses agree within `2.0e−13` relative. Final response
differences are below `2.9e−8` relative, consistent with the Float32 density
stored in VTU versus the optimizer's in-memory Float64 field. The optimization
finishes all 12 updates, with final volume fraction `0.3992132` and the
displacement projection below its upper bound of 60.

## Superseded whole-row load

Before this correction, whole-row selection covered 25% of the right face for
the 8-row mesh, applying −0.25 total force despite the case specifying 20%.
The old independent comparison and application outputs remain archived at
[`displacement-constraint-independent-reference-pre-fix-25pct/`](../docs/assets/data/displacement-constraint-independent-reference-pre-fix-25pct/).
The revised exact patch reduces initial compliance by about 35.9% relative to
that former load discretization and the displacement projection by about
20.0%; those differences are from correcting the applied load area.

## Reproduction

The independent assembly, traction integration, sparse solve, responses,
residuals, and reactions are implemented separately from the C++/deal.II
application. It reads the stored VTU density with the Python standard library
and uses NumPy/SciPy for the calculation. Reproduce it with:

```bash
python3 tests/run_with_memory_limit.py --memory-mib 4096 -- \
  build/reference-venv/bin/python \
  benchmarks/displacement_constraint_reference.py \
  --case cases/elasticity-displacement-constraint-2d.json \
  --density-vtu docs/assets/data/displacement-constraint-independent-reference/final-density.vtu \
  --application-summary docs/assets/data/displacement-constraint-independent-reference/application-summary.json \
  --output docs/assets/data/displacement-constraint-independent-reference/independent-reference.json
```

The current application history, resolved case, timing, linear-solve trace,
final VTU, and independent JSON are under
[`docs/assets/data/displacement-constraint-independent-reference/`](../docs/assets/data/displacement-constraint-independent-reference/).
