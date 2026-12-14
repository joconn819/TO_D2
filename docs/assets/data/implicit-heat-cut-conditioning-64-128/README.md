# Sampled heat cut-conditioning extension

This archive contains nine fixed-density sampled-ellipse analyses on 64×64, 96×96, and 128×128 background-cell grids. Each case has its input JSON, row-major level-set CSV, resolved JSON, staged solver CSV, and response JSON. `summary.json` collects the setup and all nine responses.

The runs use the Serial backend, density 0.65, source 4, Nitsche penalty 10, and ghost penalty 0.5. The ellipse semiaxes are 0.72 and 0.43 on `[-1.2,1.2]²`; centers are `(0,0)`, `(0.025,0.025)`, and `(0.037,0.037)`. These are fixed-density solves with zero optimizer updates.

To replay one case from the repository root:

```sh
ulimit -v 4194304
python3 tools/topd2.py run \
  docs/assets/data/implicit-heat-cut-conditioning-64-128/ellipse-128x128-center-0.025-0.025/case.json \
  --executable build/repo-serial/topd2 \
  --output-dir build/implicit-heat-cut-conditioning-128-0.025
```

The response JSON normalizes `resolved_case` to the archived sibling resolved file. The input case and sample CSV are sufficient to reproduce each run.
