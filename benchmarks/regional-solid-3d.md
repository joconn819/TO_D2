# Regional materials in 3D voxel solid reanalysis

Generated 3D heat and cantilever elasticity cases can preserve named
materials through thresholding and solid reanalysis. The verified mask
determines which cells contribute stiffness. Retained cells use their full
regional property, and removed cells contribute no stiffness or heat source.
Fixed-solid and keep-out roles must agree with the realized mask. The
traction patch and support face, or the heat sink, must remain present.

The regional reanalysis uses independent SciPy Q1 assembly. It requires
NumPy and SciPy in the Python environment running the case. Its JSON records
the resolved-case, realization-record and mask hashes, material voxel counts,
and response and balance metrics. The voxel STL describes the exterior
surface. The region map and resolved case carry the material assignments.

This path supports one uniform load, SIMP, OC or MMA, and at most 32,768
cells. Assembled elastic cases can use
[distinct Poisson ratios](variable-poisson-3d.md). A separate
[2D path](regional-solid-2d.md) supports planar solids. Imported meshes,
multiple loads and variable Poisson ratios remain unsupported.
The solid Q1 solve is a bounded reference implementation.

## Verification

The [archived runs](../docs/assets/data/regional-solid-3d-20261220/) use 8×8×8
grids on Serial and CUDA. Each retains 511 cells and preserves the fixed
regions. The heat and elasticity regional compliances are 0.28710458 and
1.92561093. Uniform-property Q1 controls agree with native solid reanalysis
within 2e−8 relative tolerance. Doubling every material property halves
compliance on the same mask. A conflicting keep-out is rejected. The
largest reported free residual is 9.05e−11.

The archived runs were refreshed with the CMake target's
`projection-bin/topd2` executable after an older build-tree executable was
identified. The executable hashes in the archive identify the refreshed runs.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  build/reference-venv/bin/python tests/check_regional_solid_3d.py \
  --executable "$PWD/build/repo-serial/projection-bin/topd2" --backend serial
```

Repeat with the CUDA executable and backend. Set the CUDA toolkit library
path for the local installation when needed.
