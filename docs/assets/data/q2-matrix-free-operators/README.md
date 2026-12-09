# Q2 generic matrix-free operator checks

These four small fixed-budget cases exercise Q2 heat and cantilever elasticity with the generic FEValues `matrix_free` operator in 2D and 3D. Each run is archived for Kokkos Serial and CUDA design kernels. State assembly, FE operator application, and linear solves remain CPU-side.

The CTest run passed 24 checks: CPU/CUDA runs and output checks, backend parity, and assembled-versus-matrix-free objective/history/density comparisons. The maximum objective differences between assembled and matrix-free were 4.31e-13 (2D heat), 1.84e-13 (3D heat), 6.03e-11 (2D elasticity), and 9.80e-12 (3D elasticity); final density values were identical on these grids. Backend objective-history differences were at most 2.39e-12.

These are smoke checks, not convergence or scale measurements. The current `matrix_free` path uses generic FEValues local loops; native deal.II `matrix_free_cpu` remains Q1-only. Each backend folder stores its optimization history, solver trace, timing, resolved configuration, optimization summary, and final density VTU. `manifest.json` records case dimensions and numerical differences. Source inputs are the `cases/heat-q2-matrix-free-*.json` and `cases/elasticity-q2-matrix-free-*.json` files at the repository root.
