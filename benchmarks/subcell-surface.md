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
