# 173×153 cut-elasticity resolution check

This 26,469-sample background is the next grid above 169×151, near the sampled model’s 12,000-DoF guard. It uses the same bounds `[-1.2,1.2]×[-1.1,1.1]`, ellipse semi-axes `(0.72,0.48)`, and placement centers documented in the [169×151 archive](../resolution-169x151/README.md). Its sampled level sets use the same normalized ellipse formula. The model reaches 11,424–11,440 displacement DoFs, leaving 560 DoFs of cap margin.

Each placement has five fixed-density runs for no ghost penalty (`γ=0, ω=1.8`), the previous setting (`γ=0.5, ω=1.6`), and the tuned setting (`γ=0.625, ω=1.8`):

| Placement | Minimum cut fraction | DoFs | No penalty iters / median ms | Previous iters / median ms | Tuned iters / median ms |
|---|---:|---:|---:|---:|---:|
| p0 | 6.76e−6 | 11,440 | 693 / 248.98 | 72 / 26.09 | 57 / 20.58 |
| p1 | 4.17e−6 | 11,436 | 1,189 / 425.49 | 72 / 26.31 | 57 / 20.69 |
| p2 | 6.79e−7 | 11,424 | 1,035 / 370.47 | 72 / 26.28 | 58 / 21.28 |

The tuned setting reduces iterations by 14–15 versus the prior setting and lowers median solve time by 19.0–21.4%. All 45 runs reproduce their iteration counts; no cut quadrature is empty and the maximum normalized residual is `4.98e−12`. The smallest cut fraction on this grid is `6.79e−7`, while the 169×151 p1 geometry remains the more severe represented cut at `2.69e−8`. Iterative cases explicitly set 10,000 maximum iterations and `1e−12` relative tolerance. Direct UMFPACK is excluded by its 10,000-node case cap.

- `cases/`: nine replayable cases.
- `levelsets/`: three 173×153 ellipse samples.
- `five-repeat-results.json`: all 45 measured runs.
- `results.json`: median and worst-case summaries.

This extends the fixed-density state-solver check close to the model cap; it does not establish a uniform conditioning bound, optimization result, or SAND KKT preconditioner improvement.

Replay from the repository root:

```sh
python3 tools/topd2.py validate docs/assets/data/implicit-elasticity-cut-preconditioning/resolution-173x153/cases/p2-tuned.json
python3 tools/topd2.py run docs/assets/data/implicit-elasticity-cut-preconditioning/resolution-173x153/cases/p2-tuned.json \
  --executable build/repo-serial/topd2 --backend serial \
  --output-dir /tmp/topd2-elasticity-173x153-p2-tuned
```
