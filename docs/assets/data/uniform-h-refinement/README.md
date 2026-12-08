# Uniform structured h-refinement smoke suite

`mesh.refinement_level` is now a case input for generated structured rectangles and boxes. Each level bisects every grid interval in every active dimension, so level 1 doubles `nx` and `ny` in 2D and doubles `nx`, `ny`, and `nz` in 3D. The input subdivision counts remain in the resolved case; `mesh.effective_subdivisions` records the grid passed to the solver. Filter radius and boundary patches remain defined in physical/normalized coordinates. In 2D, realization attachment cell ranges are expanded to cover the same physical boundary segment on the refined grid.

The preflight limits effective cell counts to 32,768 in 2D direct-solver cases, 131,072 in 2D iterative cases, 8,192 in 3D direct-solver cases, and 65,536 in 3D iterative cases. The compiled CLI enforces the same limits, including for direct CLI calls. These are conservative guardrails for this machine and current implementation, not performance guarantees.

## Results

Four small integration cases exercise elasticity and heat in 2D and 3D, each at refinement level 1. All four were run with Kokkos Serial and CUDA, under an 8 GiB virtual-memory limit and single-thread settings. The state solves and finite-element assembly run on the CPU for both backends; CUDA covers Kokkos design kernels. CPU/CUDA objective, volume, change, and gray-fraction histories pass the parity checker. Maximum absolute history differences range from 2.28e-15 to 2.20e-13. Peak process RSS ranged from 280,556 to 289,028 KiB.

The fixed-budget results are smoke evidence for case resolution and backend parity, not mesh-convergence or optimization-quality results. No local refinement, p-refinement, hp refinement, mesh transfer, or estimator-driven refinement is implemented yet.

See `manifest.json` for per-case metrics and `*/case.json`, `*/serial/`, and `*/cuda/` for inputs, resolved settings, histories, linear-solver traces, timing summaries, density fields, and process memory records.
