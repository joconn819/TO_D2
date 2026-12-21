# Regional materials in planar solid reanalysis

Generated 2D heat and plane-strain cantilever cases can retain named
materials through voxel thresholding and planar solid reanalysis. The
independent SciPy Q1 solve uses the exported mask, full properties in retained
cells and zero contributions from removed cells. It checks fixed roles,
support and traction coverage, or the configured heat-sink rows. The result
records material cell counts and hashes of the profile and resolved case.

Run with NumPy and SciPy in the Python environment. The path supports SIMP,
Q1, one uniform load and at most 32,768 cells. Elastic materials may use
distinct Poisson ratios with the [assembled variable-ratio path](variable-poisson-2d.md).
The exterior STL carries geometry, while the resolved case
and region map carry material assignments. Imported meshes and multiple
loads remain outside this path.

## Verification

The [archived runs](../docs/assets/data/regional-solid-2d-20261220/) use 8×8
grids. Regional heat and elasticity compliances are 0.29087162 and
7.87700074. Both backends match. Uniform controls agree with native solid
reanalysis within 2e−8 relative tolerance. Doubling all material properties
halves compliance on the same mask. An incompatible keep-out is rejected.
These are integration checks on short runs.

The archived runs were refreshed with the CMake target's
`projection-bin/topd2` executable after an older build-tree executable was
identified. The executable hashes in the archive identify the refreshed runs.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  build/reference-venv/bin/python tests/check_regional_solid_2d.py \
  --executable "$PWD/build/repo-serial/projection-bin/topd2" --backend serial
```

Repeat with the CUDA executable and backend. Set the CUDA toolkit library
path for the local installation when needed.
