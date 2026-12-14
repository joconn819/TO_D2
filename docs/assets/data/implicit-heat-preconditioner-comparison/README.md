# Sampled cut heat preconditioner comparison

Twenty-four fixed-density Serial solves compare SSOR(ω=1.4) with Jacobi on all twelve cases in the 64×64 through 192×192 cut-conditioning ladder. Geometry, density, source, Nitsche penalty, ghost penalty, and CG tolerance are matched. `summary.json` records every response, iteration count, true residual, heat balance, preconditioner setup time, linear solve time, and end-to-end process time.

Replay a case from the repository root with:

```sh
ulimit -v 4194304
python3 tools/topd2.py run \\
  docs/assets/data/implicit-heat-preconditioner-comparison/ellipse-192x192-center-0.037-0.037-ssor.json \\
  --executable build/repo-serial/topd2 \\
  --output-dir build/implicit-heat-preconditioner-replay
```

The case JSON references its level-set CSV in the 64–192 archive. No optimizer was run.
