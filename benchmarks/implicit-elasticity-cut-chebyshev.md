# Chebyshev screen for severe cut elasticity

This fixed-density experiment compares Chebyshev polynomial preconditioning against the tuned SSOR reference on the same 169×151 sampled p1 ellipse, with 11,040 displacement DoFs and a minimum intersected quadrature fraction of 2.69e−8. All cases use the same affine manufactured displacement, Q1 plane strain, symmetric Nitsche boundary enforcement, ghost penalty γ=0.625, and CG relative tolerance 1e−12. The only changed settings are the preconditioner family and Chebyshev degree. Five independent process repeats were run per setting; outputs were written under `/tmp`, outside `results/`.

| Preconditioner | CG iterations | Median solve time (ms) | Median process time (s) | Maximum normalized residual |
|---|---:|---:|---:|---:|
| SSOR, ω=1.8 | 56 | 20.02 | 0.471 | 9.22e−13 |
| Chebyshev, degree 2 | 221 | 38.96 | 0.492 | 8.14e−13 |
| Chebyshev, degree 4 | 124 | 41.98 | 0.493 | 7.22e−13 |
| Chebyshev, degree 8 | 78 | 52.03 | 0.506 | 9.81e−13 |

Chebyshev converges cleanly, but none of the tested degrees improves this cut-elasticity solve. Degree 8 is the strongest Chebyshev result in iteration count, yet its median linear-solve time is 2.60× SSOR and its process median is 7.5% higher. Preconditioner setup is about 0.11–0.14 ms for all four methods. Maximum manufactured L2 displacement error is below 2.0e−11, and the runs have no empty cut quadrature. Keep SSOR as the choice for this sampled elasticity path; the Chebyshev selector is experimental and does not replace it.

This is one fixed geometry, one manufactured right-hand side and one mesh. It is not evidence about different boundary/load conditions, larger state systems or the SAND KKT preconditioner. The production optimizer remains stopped.

## Reproduction

The case files and level set are archived under [`docs/assets/data/implicit-elasticity-cut-preconditioning/chebyshev-p1/`](../docs/assets/data/implicit-elasticity-cut-preconditioning/chebyshev-p1/). The five-repeat JSON records contain per-run solve and process times, iteration counts and residuals.

```sh
python3 tools/topd2.py validate docs/assets/data/implicit-elasticity-cut-preconditioning/chebyshev-p1/cases/cheb8.json
python3 tools/topd2.py run docs/assets/data/implicit-elasticity-cut-preconditioning/chebyshev-p1/cases/cheb8.json \
  --executable build/repo-serial/topd2 --backend serial \
  --output-dir /tmp/topd2-elasticity-chebyshev-p1
```

## 173×153 near-cap confirmation

The three archived 173×153 placements were compared with tuned SSOR and
Chebyshev degrees 6 and 8, five process runs per setting. The
[raw results](../docs/assets/data/cut-elasticity-near-cap-20261224/results.json)
contain solve, setup and process times, iterations and residuals.

| Placement | SSOR iterations / solve ms | Chebyshev 6 | Chebyshev 8 |
|---|---:|---:|---:|
| p0 | 57 / 25.48 | 95 / 119.72 | 80 / 133.20 |
| p1 | 57 / 25.78 | 95 / 117.95 | 80 / 132.40 |
| p2 | 58 / 26.13 | 95 / 117.56 | 79 / 129.60 |

All 45 fixed-density solves pass the residual and cut-quadrature checks.
SSOR remains the faster choice on these placements. The larger 192×192
elasticity comparison is blocked by the [existing DoF guard](cut-elasticity-192-preflight.md).
No optimization was run.

```sh
ulimit -v 4194304
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
build/reference-venv/bin/python benchmarks/cut_elasticity_preconditioner_near_cap.py \
  --executable BUILD/topd2 --output /tmp/cut173.json
```
