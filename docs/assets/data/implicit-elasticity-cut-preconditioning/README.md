# Cut-elasticity comparison archive

- `cases/`: the 18 reproducible direct, CG-Jacobi, and CG-SSOR cases across three placements and two ghost-penalty values.
- `levelsets/`: the three 65×57 sampled ellipse fields.
- `comparison-results.json`: the 18 direct/iterative result records.
- `iterative-repeats.json`: five repeated records per iterative setting (60 rows).
- `quadrature-fractions.json`: direct reference records for the minimum nonmatching quadrature cut fractions.

See the [comparison report](../../../../benchmarks/implicit-elasticity-cut-preconditioning.md) for the measured summary and reproduction commands. Each case file points to the matching relative level-set CSV.
