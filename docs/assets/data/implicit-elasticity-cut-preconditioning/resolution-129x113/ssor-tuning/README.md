# 129×113 cut-elasticity SSOR tuning

This archive records a 72-case fixed-density tuning study on the three 129×113 sampled ellipses (6,410–6,412 displacement DoFs). The first sweep varies ghost penalty γ={0.25,0.375,0.5,0.625,0.75} and SSOR ω={1.4,1.6,1.8}. The upper-relaxation sweep checks γ={0.5,0.625,0.75} and ω={1.85,1.9,1.95}. Five repeated solves per placement compare γ={0.5,0.625,0.75} at ω=1.8.

- `cases/`: all 72 case inputs, with paths to the parent `levelsets/` fixtures.
- `iteration-sweep.json`: first 45 solver records.
- `upper-relaxation-sweep.json`: 27 higher-ω records.
- `near-best-five-repeats.json`: five repetitions at each of three penalties and three placements.

The tested shared setting γ=0.625, ω=1.8 converges in 49 CG iterations for all three placements. Five-repeat median solve times are 11.37–11.55 ms. γ=0.5, ω=1.8 needs 49–50 iterations; γ=0.75, ω=1.8 also needs 49. Raising ω above 1.8 increases iterations and time in this grid. All 72 sweep cases and all repeats have nonempty cut quadrature and normalized algebraic residuals below 2.26e−12. This is fixed-density state-solver evidence; it does not qualify optimization or the SAND KKT preconditioner.

Replay one archived case from the repository root:

```sh
python3 tools/topd2.py validate docs/assets/data/implicit-elasticity-cut-preconditioning/resolution-129x113/ssor-tuning/cases/p0-g0.625-w1.8.json
python3 tools/topd2.py run docs/assets/data/implicit-elasticity-cut-preconditioning/resolution-129x113/ssor-tuning/cases/p0-g0.625-w1.8.json \
  --executable build/repo-serial/topd2 --backend serial \
  --output-dir /tmp/topd2-elasticity-ssor-p0-g0625-w18
```
