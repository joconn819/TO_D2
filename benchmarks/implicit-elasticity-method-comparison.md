# Implicit elasticity NAND and SAND screen

A sampled 2×1 plane-strain plate with a free circular cutout has a fixed
left clamp and downward right-face traction. The 13×7 node grid has 72
active cells and 182 state DoFs. The two methods share the geometry,
material, initial density, area-weighted radius-0.15 filter and 0.4 volume
limit. NAND uses MMA and SAND uses dense equality SQP with state restoration.
The SAND pilot is limited to 128 cells and 512 state DoFs.

| Method | Initial compliance | Final compliance | Volume |
|---|---:|---:|---:|
| NAND, four updates | 386.147 | 205.040 | 0.4 |
| SAND, four-iteration cap | 386.147 | 377.563 | 0.4 |

The operator directional derivative agrees with a centered difference to
6.48e−9 relative. Independent state reanalysis agrees with the final SAND
compliance to 2.46e−13 relative, and the absolute PDE residual is 5.48e−13.
Projected stationarity is 727.1 at the iteration limit. These short runs
compare trajectories and provide no converged-method ranking.

The [archive](../docs/assets/data/implicit-elasticity-method-20261224/)
contains histories, physical densities, checks and provenance. Serial and
CUDA-configured builds produce identical summaries. This pilot executes
the filter and PDE on the host in both builds. Full CTest passed 349 Serial
and 585 CUDA tests under the 4 GiB address-space cap.

```sh
ulimit -v 4194304
python3 tools/cmake_build.py BUILD --parallel 1 --target implicit_elasticity_method_comparison
BUILD/projection-bin/implicit_elasticity_method_comparison OUT
ctest --test-dir BUILD --output-on-failure -R '^implicit_elasticity_method_comparison$'
```

## Conformal reanalysis

The two frozen physical fields are also solved on a cellwise triangulation
of the sampled straight-segment plate boundary. Each triangle inherits
its background-cell modulus. The same clamp, traction and plane-strain law
are used. Global triangle refinement preserves the represented geometry
and density field.

| Refinement | DoFs | NAND compliance | SAND compliance |
|---|---:|---:|---:|
| 0 | 196 | 261.793 | 399.790 |
| 1 | 688 | 290.471 | 432.755 |
| 2 | 2,560 | 302.343 | 444.656 |
| 3 | 9,856 | 306.464 | 448.651 |

The cut results were 205.040 and 377.563. The conformal responses
continue to change at the finest level and differ substantially from the
cut results. The cut method includes ghost stabilization and Nitsche
enforcement, while the conformal solve clamps the boundary strongly.
The comparison does not establish mesh convergence or operator parity.
The maximum conformal algebraic residual is below 6e−12.

## Matched mesh and cost screen

The second grid uses 16×8 background cells and the same physical radius,
material, volume target and four-iteration budget. The sampled contours
are rebuilt on each grid, so the represented geometries differ slightly.

| Background grid | Cut NAND | Cut SAND | SAND stationarity | NAND time | SAND time |
|---|---:|---:|---:|---:|---:|
| 12×6 | 205.040 | 377.563 | 727.10 | 0.015 s | 0.121 s |
| 16×8 | 240.685 | 405.805 | 260.74 | 0.022 s | 0.367 s |

Both methods satisfy the volume gate. SAND uses four QP solves and seven
state restorations on each grid. NAND times cover the update loop and its
five state solves after initial setup. SAND times include initialization.
These short, single-machine timings are indicative and do not establish a
performance ranking. Both SAND runs reach the iteration limit.

The 16×8 conformal level-3 responses are 299.439 and 455.279 at 16,608
DoFs. The cut and conformal results remain separated. The
[mesh archives](../docs/assets/data/implicit-elasticity-method-20261224/)
contain both fields and their refinement histories. Run the second grid
with `BUILD/projection-bin/implicit_elasticity_method_comparison OUT 16`.
