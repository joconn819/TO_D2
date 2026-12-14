# SSOR relaxation sweep on sampled cut heat systems

Sixty fixed-density Serial solves sweep SSOR relaxation on the twelve sampled-ellipse cases at 64×64, 96×96, 128×128, and 192×192. Only `implicit_heat_reference.ssor_omega` changes; density (0.65), source (4), Nitsche penalty (10), ghost penalty (0.5), CG tolerance, geometry, and mesh match the cut-conditioning archive. `summary.json` records response, CG iterations, true residual, heat balance, and process wall time for each case.

Replay a case from the repository root with:

```sh
ulimit -v 4194304
python3 tools/topd2.py run \
  docs/assets/data/implicit-heat-ssor-sweep/ellipse-192x192-center-0.037-0.037-ssor-1.6.json \
  --executable build/repo-serial/topd2 \
  --output-dir build/implicit-heat-ssor-replay
```

Wall times include Python runner and process startup, so use them cautiously. CG count, response, and recomputed residual are the primary outputs. No optimizer was run.
