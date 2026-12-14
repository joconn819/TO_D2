# Affine load-orientation check at the 169×151 severe cut

The p1 169×151 ellipse (11,040 displacement DoFs; minimum cut fraction `2.69e−8`) was solved under four exact affine displacement-gradient modes. The stiffness matrix and preconditioner are unchanged; each mode changes the manufactured right-hand side. The comparison includes one no-penalty solve per mode and five repeats for both stabilized settings.

| Affine mode | γ=0 iterations | γ=0.5, ω=1.6 iterations / median ms | γ=0.625, ω=1.8 iterations / median ms |
|---|---:|---:|---:|
| x extension | 3,637 | 71 / 24.75 | 57 / 19.83 |
| y compression | 3,547 | 69 / 24.06 | 57 / 20.57 |
| symmetric shear | 4,452 | 71 / 24.58 | 57 / 20.25 |
| mixed strain | 3,793 | 71 / 24.72 | 57 / 20.15 |

Five repeats reproduce each stabilized iteration count. The tuned setting lowers median solve time by 14.5–19.9% relative to the previous setting across these four right-hand-sides. No cut cell has empty interface quadrature; the largest residual in the stabilized repeats is `1.61e−12` (the four one-shot no-penalty runs peak at `8.92e−12`). The no-penalty iterations are one run per mode, so timing comparisons use only the repeated stabilized settings. All cases explicitly request 10,000 iterations and `1e−12` relative tolerance.

- `cases/`: twelve replayable cases.
- `single-run-results.json`: one matched record per mode and setting.
- `stabilized-five-repeat-results.json`: five repeats per mode for both stabilized settings.
- `summary.json`: concise cross-mode iteration and timing summary.

Replay from the repository root:

```sh
python3 tools/topd2.py validate docs/assets/data/implicit-elasticity-cut-preconditioning/resolution-169x151/load-orientation-check/cases/symmetric-shear-tuned.json
python3 tools/topd2.py run docs/assets/data/implicit-elasticity-cut-preconditioning/resolution-169x151/load-orientation-check/cases/symmetric-shear-tuned.json \
  --executable build/repo-serial/topd2 --backend serial \
  --output-dir /tmp/topd2-elasticity-p1-symmetric-shear
```

This checks right-hand-side variation for the fixed-density sampled state solver. It does not qualify other geometries, optimization, or the SAND KKT preconditioner.
