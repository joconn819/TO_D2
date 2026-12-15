# Local heat refinement and design transfer

An independent 2D Q1 fixture separates a 4×4 design grid from the analysis
mesh. The local policy splits the upper-right 2×2 group of parent cells
into four children each. A uniform 8×8 mesh provides a comparison.
Hanging vertices on coarse edges use linear interpolation of the two
endpoints. The resulting prolongation is applied to stiffness and load
before the free-temperature solve.

Each child inherits its parent’s design value and role. Two fixed-solid
cells and one fixed-void cell retain their areas. The left boundary remains
the cold sink. The density filter operates on the unchanged design grid
with a physical radius of 0.38. A uniform source acts over the domain.
The reported volume fraction uses only the design area.

| Analysis | Cells | Hanging vertices | Compliance | Free residual |
|---|---:|---:|---:|---:|
| Coarse | 16 | 0 | 3.02141 | 1.56e−15 |
| Local | 28 | 4 | 3.17162 | 1.65e−15 |
| Uniform | 64 | 0 | 3.27368 | 5.47e−15 |

A nonuniform frozen design has volume fraction 0.4052108191 on all three
meshes. The local filtered directional derivative agrees with centered
differences to 2.3e−9 relative. A serialized checkpoint at the coarse-to-local
transition reproduces two subsequent projected-gradient steps exactly.
The checkpoint records source and target mesh identities.

The deal.II fixture in `Models/LocalHeatTransfer.cc` independently reproduces
the three responses and verifies the filtered derivative and serialized
checkpoint replay. Its focused CTest is `local_heat_transfer`. The model
uses a bounded local policy and the test uses a projected-gradient update
and a checkpoint format separate from the application's MMA checkpoint.
Case-file integration, general local policies, hp refinement, and realized
geometry comparisons remain open.

Run with NumPy and SciPy from `benchmarks/reference-requirements.txt`.

```bash
OPENBLAS_NUM_THREADS=1 python3 benchmarks/local_heat_transfer_reference.py
OPENBLAS_NUM_THREADS=1 python3 tests/test_local_heat_transfer_reference.py
python3 tools/cmake_build.py build/repo-serial --parallel 1 --target test_local_heat_transfer
ctest --test-dir build/repo-serial -R '^local_heat_transfer$' --output-on-failure
```

[Recorded results and checkpoint](../docs/assets/data/local-heat-transfer/reference.json)

## Selected hp policy

The deal.II fixture also supports global Q2 on the 4×4 grid and an hp
policy that first refines the upper-right quadrant and then uses Q2 on
the four children of the upper-right parent. The other cells use Q1.
The design grid and physical filter remain unchanged.

| Policy | Global DoFs | Compliance |
|---|---:|---:|
| Coarse Q1 | 25 | 3.02141 |
| Local Q1 | 41 | 3.17162 |
| Selected hp | 57 | 3.22037 |
| Uniform Q1 refinement | 81 | 3.27368 |
| Global Q2 | 81 | 3.35846 |

The global Q2 result matches an independent tensor-product assembly to
less than 1e−10. The hp filtered-gradient relative error is 1.30e−10
and the free residual is 1.88e−15. The design and passive-role geometry
are unchanged across policies. The selected region is fixed by geometry;
an error estimator and reoptimized or realized-solid comparisons remain
open. DoF counts describe the size of the systems and do not establish
a runtime advantage.
