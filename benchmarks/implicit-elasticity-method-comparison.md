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
