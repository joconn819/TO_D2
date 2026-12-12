# Refined 3D elasticity with generated domain regions

This is a 16×16×32 NAND cantilever integration and realization check. It extends the small generated-region smoke case to the requested refined grid, using CPU Serial and CUDA Kokkos design kernels. It is a fixed 15-update result: both backends stop at the iteration limit and the 0.1 move limit, so it is not a convergence or academic qualification claim. The existing density-weighted BESO filter is unchanged.

## Reproduction

```sh
python3 tools/topd2.py run cases/elasticity-domain-regions-16x16x32.json \
  --executable build/repo-serial/topd2 --backend serial \
  --output-dir /tmp/elasticity-domain-regions-16x16x32-serial
```

Run the same case with the CUDA-enabled executable and `--backend cuda`. The saved case selects matrix-free CG-Jacobi for the FE solve and two-field density filtering. Use sequential runs and the repository memory wrapper for constrained machines.

## Grid, regions, and load

The generated domain is 16×16×32 cells over `[0,2] × [0,1] × [0,1]`, with 28,611 displacement DoFs. The right-face traction is integrated over the centered 20% × 20% patch, producing a resultant of −0.04. The full left clamp is retained. A 512-cell solid web and one-cell keep-out leave 7,679 active design variables. The target volume fraction applies to those active variables; final active volume is 0.4.

| Backend | Initial compliance | Final compliance | Final volume | Gray fraction | Updates |
| --- | ---: | ---: | ---: | ---: | ---: |
| CPU Serial | 0.8358106555434935 | 0.1384649319489292 | 0.4000000000000004 | 0.3216553 | 15 |
| CUDA design kernels | 0.8358106555434928 | 0.1384649319486790 | 0.4000000000000050 | 0.3216553 | 15 |

The CPU/CUDA history check passes using the existing `1e-9` relative and `1e-11` absolute tolerances. The final objective difference is about 2.5e-13. Regional artifact checks confirm the fixed-solid web, keep-out, and active-only volume accounting for both backend outputs. The FE analysis remains host-side; CUDA here covers the Kokkos design kernels.

## Whole-voxel realization

The CPU density field was realized at threshold 0.48. The threshold retained 3,595 voxels; preserving the full-face clamp added 320 voxels, for 3,915 total. The exported STL has 6,376 boundary triangles, enclosed volume 0.955810546875 m³, and surface area 10.9375 m². Validation reports a watertight, consistently oriented, positive-volume, vertex-manifold surface, with zero relative volume error against the voxel mask. An independent full-material 3D CG-Jacobi solve of the realized voxel mask uses 16,644 DoFs and returns compliance 0.105877528, maximum displacement 2.682667, free residual 7.12e-11, and vertical force imbalance 2.70e-11. Its applied load is −0.04 and its support reaction is +0.039999999973. The solid solve completed in 0.65 s at 97,552 KiB peak RSS under the same 4 GiB process cap. This closes the geometry, attachment, and equilibrium check for this fixed-budget case; it does not establish optimization convergence or mesh-independent topology quality.

![Isometric preview rendered from the realized 16×16×32 STL](../docs/assets/data/elasticity-domain-regions-16x16x32/solid-preview.png)

## Archived files

The case, CPU/CUDA histories and summaries, role map, density field, linear solve traces, realization record, mask, preview, STL, and independent solid-only response are archived in [`docs/assets/data/elasticity-domain-regions-16x16x32/`](../docs/assets/data/elasticity-domain-regions-16x16x32/).
