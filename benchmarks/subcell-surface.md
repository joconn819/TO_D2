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
