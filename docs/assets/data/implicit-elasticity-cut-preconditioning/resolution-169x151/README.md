# 169×151 cut-elasticity resolution check

The 169×151 sampled background has 25,519 nodal samples. It retains bounds `[-1.2,1.2]×[-1.1,1.1]`, ellipse semi-axes `(0.72,0.48)`, and the same three centers and analytic normalized ellipse fields listed in the [145×129 archive](../resolution-145x129/README.md). The model accepts all placements at 11,022–11,040 displacement DoFs, below its 12,000-DoF guard.

Five fixed-density repetitions compare no ghost penalty at `γ=0, ω=1.8`, the prior `γ=0.5, ω=1.6`, and tuned `γ=0.625, ω=1.8`:

| Placement | Minimum cut fraction | DoFs | No penalty iters / median ms | Previous iters / median ms | Tuned iters / median ms |
|---|---:|---:|---:|---:|---:|
| p0 | 7.45e−5 | 11,026 | 595 / 205.28 | 71 / 25.06 | 56 / 20.09 |
| p1 | 2.69e−8 | 11,040 | 4,226 / 1,470.30 | 71 / 25.20 | 56 / 19.74 |
| p2 | 4.74e−6 | 11,022 | 755 / 261.66 | 71 / 24.81 | 56 / 19.74 |

The severe p1 cut takes 4,226 iterations without stabilization and 56 with the tuned setting. Every repeated run reproduces its iteration count; all cut quadrature is nonempty and normalized residuals stay below `3.63e−12`. The case-level `solver_options` are explicit (`maximum_iterations=10000`, `relative_tolerance=1e−12`) and are now honored by the sampled elasticity solver. Direct UMFPACK remains unavailable above 10,000 nodal samples.

- `cases/`: nine replayable cases.
- `levelsets/`: the three 169×151 ellipse samples.
- `results.json`: median and worst-case summaries.
- `five-repeat-results.json`: all 45 measured runs.
- `tuning/`: the 36-case local penalty/relaxation sweep and its README.
- `load-orientation-check/`: four affine right-hand-sides on the severe p1 cut with five repeated stabilized solves each.

This confirms the fixed-density state-solver improvement on a third grid, including a cut fraction smaller than those observed in the earlier grids. Four affine strain orientations on p1 also retain the tuned iteration advantage; see [`load-orientation-check/README.md`](load-orientation-check/README.md). It does not qualify optimization or the SAND KKT preconditioner.

Replay from the repository root:

```sh
python3 tools/topd2.py validate docs/assets/data/implicit-elasticity-cut-preconditioning/resolution-169x151/cases/p1-no-penalty.json
python3 tools/topd2.py run docs/assets/data/implicit-elasticity-cut-preconditioning/resolution-169x151/cases/p1-no-penalty.json \
  --executable build/repo-serial/topd2 --backend serial \
  --output-dir /tmp/topd2-elasticity-169x151-p1-no-penalty
```
