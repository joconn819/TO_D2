# Q2 assembled 2D elasticity smoke cases

These four-iteration cases exercise Q2 optimization for both 2D cantilever and half-MBB benchmarks. Each uses an 8×4 cell grid, assembled finite-element operators, sparse direct state solves, and a target volume fraction of 0.4. Serial and CUDA design-kernel runs both completed; the maximum absolute difference across objective, volume, update, and grayness history values was 5.68e-12 for the cantilever and 1.76e-9 for half-MBB.

The cases verify degree-aware FE construction and quadrature in both assembled elasticity optimization paths. They are fixed-budget smoke runs, not mesh convergence or optimizer-quality studies. The estimated unconstrained Q2 displacement DOF count is 306 per case. Q2 remains unsupported for 3D and matrix-free paths; standalone analysis and solid reanalysis still use Q1.

Each benchmark folder includes its case input and CPU/CUDA histories, summaries, resolved settings, timing records, and final density VTUs.
