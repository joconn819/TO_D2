# Experimental BESO probe (not qualified)

This 64×32, single-load elasticity cantilever run exercises the current BESO prototype on CPU Serial with assembled CG-Jacobi. It uses one-field sensitivity smoothing, linear SIMP (p=1), a full-solid initial design, a 0.4 volume target, and 80 updates.

The final design is binary and has volume fraction 0.399902 with zero gray cells. The run reaches its 0.399902 target volume with a fragmented topology and a strongly nonmonotone history, ending at compliance 20.269938 after 80 updates. Its initial compliance 1.258040 is from a full-solid, over-volume design and is not a matched comparison. The run stops at its iteration limit; the prototype has not passed its design-quality or convergence gate.

The optimizer currently pins the cantilever clamp and centered load cells, uses normalized forward sensitivity smoothing, changes at most two percent of the cells per update, and rounds the volume target down to whole cells. Support is limited to a single-load 2D elasticity cantilever, identity or one-field sensitivity mapping, linear SIMP/RAMP, no regularization, and zero density lower bound. More refinement, a stable topology, and matched academic comparisons remain open.

The CUDA design-kernel repeat matches CPU Serial exactly across all 81 history rows (compliance, volume, changed fraction, and gray fraction) and all 2,048 final density values. Finite-element state solves remain CPU-side. This confirms backend parity for the prototype, not design quality.

Artifacts:

- `case.json`: source case input
- `resolved.json`: resolved run settings
- `history.csv`: objective, volume, update fraction, and gray fraction by iteration
- `summary.json`: final metrics and stop reason
- `density.vtu`: full final binary density field
- `timing.json`: application phase timings
- `cuda/`: matching CUDA history, summary, resolved settings, density, timing, and parity note
