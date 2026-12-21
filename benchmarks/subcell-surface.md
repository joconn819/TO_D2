# Comparing subcell and voxel surfaces

## Geometry contract

The [fixture](fixtures/subcell-hole-neck.json) has 13×9×3 cells of size
0.1×0.1×0.05. Read each row from x-min to x-max, with y increasing down
the file. Repeat the plane at all three depths. The left block has a
3×3 through-hole. A one-cell-wide neck connects it to the right pad.
The three samples at x-index 11, y-index 4 tie the threshold and are
retained. The load tag restores the three missing samples at the right
end. Support and load samples with positive face overlap are set to unit
density before either method runs.

The reference mask has 174 cells and volume 0.087. Both methods must give
one connected, closed, consistently oriented surface with cyclic vertex
links and Euler characteristic zero, as required for one handle. The
subcell volume must lie in [0.0783, 0.0957], within 10% of the voxel
reference. This is a fixture tolerance for a coarse grid.

Use the cell centers as interpolation nodes and extend their values
to the box faces by constant extrapolation along boundary normals. Split
each resulting rectangular interval into the six tetrahedra defined by
the permutations of the coordinate axes, with the same body diagonal
throughout. Interpolate linearly within each tetrahedron and cap the surface
by clipping the matching triangles on the physical box. Resolve exact ties
in favor of material with a positive signed offset of 1e-7 in density.
Check topology and volume after writing and reading the STL.

Run the voxel contract with
`python3 -m unittest discover -s tests -p 'test_subcell_fixture.py'`.

## Marching tetrahedra results

Both the fixture and the archived 24×12×12 prismatic cantilever pass STL
round-trip checks for closed edges, winding, vertex links and positive
enclosed volume. Each surface has one component and Euler characteristic
zero. Clipping coplanar STL facets to each rectangular patch preserves the
specified areas. The cantilever clamp area is 1 and load area is 0.04.
The fixture patches each have area 0.0108.

| Solid | Method | Volume | Surface area | Triangles |
|---|---|---:|---:|---:|
| Fixture | Whole voxels | 0.087000 | 2.06000 | 592 |
| Fixture | Marching tetrahedra | 0.087375 | 2.03864 | 2,080 |
| Cantilever | Whole voxels | 0.824074 | 9.36111 | 2,696 |
| Cantilever | Marching tetrahedra | 0.820191 | 8.18426 | 7,614 |

The cantilever surface area falls 12.57% while volume falls 0.47%.
The 76 restored cells match the [voxel study](prismatic-cantilever-3d.md).
The comparison uses the archived density at threshold 0.5. The mesh is
piecewise planar and can depend on the chosen body diagonal. This is a
standalone geometry test. It does not qualify subcell mechanical responses.

The comparison used 37,784 KiB peak RSS and 0.78 seconds wall time.
[STLs and measurements](../docs/assets/data/subcell-surface-20261221/)
include both methods. Regression tests also cover analytic planar cuts in
a translated anisotropic box, empty and tied fields, and all 255 nonempty
binary patterns on a 2×2×2 grid.

```sh
ulimit -v 4194304
python3 -m unittest discover -s tests -p 'test_marching_tetrahedra.py'
timeout 60 python3 benchmarks/subcell_surface_comparison.py --output /tmp/subcell-check
```

## Mechanical response on the same two STL files

Independent P1 tetrahedral analysis keeps the full x-min clamp and
integrates the −1 vertical traction on the central 0.2×0.2 x-max patch.
The integrator clips each boundary triangle, carrying its three linear
basis functions to the new vertices. Each subtriangle contributes its
area times the average of the three vertex values. Both surfaces preserve
clamp area 1, load area 0.04, vertical resultant −0.04 and moment
(0.02, 0, −0.08) about the origin. The maximum relative free residual is
below 1e-10 and all force and moment errors are below 2e-12.

| Surface | Tetrahedra | Largest element volume | Compliance | RMS von Mises | Peak element von Mises |
|---|---:|---:|---:|---:|---:|
| Voxel | 7,817 | 2.78e-4 | 0.115595 | 0.37264 | 1.187 |
| Subcell | 21,765 | 2.86e-4 | 0.116184 | 0.37595 | 1.139 |
| Voxel | 22,462 | 1.04e-4 | 0.118462 | 0.37900 | 1.158 |
| Subcell | 35,518 | 1.09e-4 | 0.117523 | 0.37867 | 1.731 |

Subcell compliance is 0.51% higher on the first pair and 0.79% lower
on the second. The ordering changes with resolution. Neither a stiffness
advantage nor a converged peak follows from this comparison. The
[grid-solid Q1 reference](prismatic-cantilever-3d.md) on the original
voxel mask gives compliance 0.1208324.

Default TetGen boundary refinement exceeded the 100,000-tetrahedron cap
on the subcell STL at both preliminary settings. The comparison above
uses the same fixed-boundary option on both surfaces and limits added
points to 7,000. Requested element volumes of 2e-4 and 5e-5 are meshing
targets. The table shows measured maxima. Preserving very small subcell
facets produced elements as small as 4.23e-16, so local stress and
conditioning deserve particular caution. The 60,000 estimated and
100,000 generated element limits remain intact.

The [report and mesh files](../docs/assets/data/subcell-analysis-20261221/)
also include the displacements. The four solves used 836,248 KiB peak
RSS and 16.36 seconds. Reproduce with NumPy, SciPy and TetGen.

```sh
ulimit -v 4194304
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
timeout 180 python3 benchmarks/subcell_reanalysis.py /tmp/subcell-analysis
python3 tests/test_remeshed_volume.py
```
