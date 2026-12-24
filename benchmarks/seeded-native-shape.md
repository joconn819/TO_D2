# Resolved circular hole initialization

`seed_circular_hole_2d` subtracts a disk from the negative level-set
domain using the maximum of the original field and the disk interior
function. It requires the disk to lie in strictly interior background
cells, rejects unresolved and node-contact seeds, and preserves nodal
values in existing cut cells. These conservative checks limit placement
near boundaries.

The geometry test verifies one additional closed interface component
and compares removed area with the analytic disk area on 33, 65 and
129 node grids. Absolute errors decrease from 0.00208 to 0.000128.
The native heat and plane-strain elasticity pilots start with a resolved
new hole and take three analytic contour descent steps at 25 nodes.
Each step reduces native compliance and preserves the seeded area
within 1e−10. The heat hole uses the embedded homogeneous temperature
condition, so its boundary acts as a heat sink. Elastic holes are free
interfaces. The test does not select seed locations automatically or
assess the benefit against an area-matched unseeded design.

Both builds pass the [focused checks](../docs/assets/data/seeded-native-shape-20261224/).
Reproduce with `ctest --test-dir BUILD -R '^(levelset_hole_seeding2d|implicit_(heat|elasticity)_seeded_evolution)$' -V`.
