# Fixed-density direct and iterative references · 2D

Roadmap task [2.B.1](https://joconn819.github.io/TO_D2/plan.html#task-2-b-1) adds a reproducible zero-update `fixed_density_reference` run mode. It evaluates the normal initial design and writes the response, density, solver trace, and timing outputs without taking an optimizer update. For these fixtures, the initial density is uniform at the target volume fraction 0.4.

Two small cases compare assembled `SparseDirectUMFPACK`, assembled `CGJacobi`, and generic FEValues matrix-free `CGJacobi` against the iteration-zero response from an optimization run with identical inputs:

| Physics / mesh | Direct reference response | Assembled CGJacobi | Matrix-free CGJacobi | Maximum relative difference |
|---|---:|---:|---:|---:|
| Heat · 8×8 · thermal compliance | 8.916198788026 | 8.916198788026 | 8.916198788026 | 8.57e-15 |
| Elasticity · 8×4 · compliance | 127.211841407924 | 127.211841407927 | 127.211841407928 | 2.98e-14 |

Both direct responses match the corresponding optimization initial response. All solver paths preserve the same density values and volume. The comparison passes the declared 1e-4 relative response tolerance by several orders of magnitude.

The cases ran with CPU Serial and CUDA-enabled Kokkos Serial/CUDA backends. All 10 CPU CTest steps and all 20 Serial/CUDA steps in the CUDA build passed. CUDA here exercises Kokkos design-field work; deal.II assembly and the PDE solves remain CPU-side. These are solver-reference checks, not performance or GPU finite-element results.

## Reproduction inputs and outputs

The four cases for each physics are checked in under `cases/`: direct fixed-density reference, iterative assembled fixed-density reference, iterative matrix-free fixed-density reference, and the one-update optimization case used to compare its initial row. The CTest suite wires the same cases for Serial and CUDA and checks response, volume, and exact density-field equality.

- [Case and output archive](../docs/assets/data/fixed-density-reference-2d/)
- [Response and density comparison check](../tests/check_fixed_density_reference.py)
- [CTest registrations](../CMakeLists.txt)
