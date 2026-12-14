# Cut-elasticity comparison archive

- `cases/`: the 18 reproducible direct, CG-Jacobi, and CG-SSOR cases across three placements and two ghost-penalty values.
- `levelsets/`: the three 65×57 sampled ellipse fields.
- `comparison-results.json`: the 18 direct/iterative result records.
- `iterative-repeats.json`: five repeated records per iterative setting (60 rows).
- `quadrature-fractions.json`: direct reference records for the minimum nonmatching quadrature cut fractions.
- `ssor-sweep/cases/`: 90 fixed-density SSOR cases over six penalty values, five relaxation values, and three placements.
- `ssor-sweep/iteration-sweep.json`: the complete penalty/relaxation sweep results.
- `ssor-sweep/optimal-setting-repeats.json`: five repeated solves for `γ=0.5, ω=1.6` at each placement.
- `resolution-129x113/`: 18 iterative cases and five repeated matched SSOR settings per placement. Its `ssor-tuning/` subdirectory archives a 72-case penalty/relaxation grid and five-repeat confirmation of the selected setting.
- `resolution-145x129/`: three ellipse samples, nine replay cases, and five repeated runs for each penalty/preconditioner comparison.
- `resolution-169x151/`: 25,519-sample cases near the model DoF cap, 45 repeated comparisons, and a 36-case local SSOR tuning sweep. Iterative cases explicitly store the solver limits used for replay; its `load-orientation-check/` subdirectory checks four affine strain orientations on the severe p1 cut.
- `resolution-173x153/`: near-cap 26,469-node cases (11,424–11,440 DoFs) with five repeats per placement and solver setting.

See the [comparison report](../../../../benchmarks/implicit-elasticity-cut-preconditioning.md) for the measured summary and reproduction commands. Each case file points to the matching relative level-set CSV.
