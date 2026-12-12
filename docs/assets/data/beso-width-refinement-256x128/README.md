# Density-weighted connected BESO width-refinement artifacts

Matched 256×128 CPU Serial baseline and width-penalty runs, using the same 0.075 m density-weighted sensitivity filter and 4 GiB per-process cap.

- `baseline-*` files: width term disabled.
- `width_penalty_0004-*` files: 24-cell local-width window and penalty 0.0004.
- `metrics.json`: topology, member-width, timing, solid-response, and resource metrics.
- `comparison.png`: rendered binary cell fields, not an STL plane rendering.

The width-penalty candidate was also replayed on CUDA: the history checker passes and its selected binary field is identical to CPU. The exact case files remain in `cases/`. They regenerate density VTUs, realized STL geometry, and solid-only response outputs.
