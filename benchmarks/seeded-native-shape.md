# Resolved circular hole initialization

`seed_circular_void_2d` subtracts a disk from the negative level-set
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

## Independent conformal reanalysis

The seeded pilots also triangulate the initial and final sampled domains
and solve the corresponding P1 problems at three global refinements.
At 49 and 65 background nodes, the finest heat compliance gaps from
the native solve are 2.49% and 1.19%. The elastic gaps are 2.74% and
1.65%. Both physics show a decrease at every conformal refinement.
All checks pass on both builds.

The earlier 25- and 33-node exploratory comparisons exceeded the 5%
finest-level gap gate. The published gate remains 5% and the test grids
are refined to 49 and 65 nodes. The cut Q1 and polygonal P1 problems
have different discretizations and boundary representations. The
small decreases do not establish mesh-independent optimality.

[Conformal comparison logs](../docs/assets/data/seeded-conformal-shape-20261224/)
include all three refinement levels. The existing `seed_circular_void_2d`
API now checks interior intersected cells, resolved nodal signs and
preservation of existing cut-cell values.

## Reinitializing analytic descent

The `analytic-evolve-reinit` mode redistances after each of three
analytic descent steps and restores native area by a uniform shift.
A trial is accepted only when the active-cell set is unchanged, area
error is below 1e−10, and compliance does not exceed the preceding
accepted state. Rejected trials retain the descent step.

At 17, 25 and 33 nodes both builds pass. Elasticity at 33 nodes accepts
one of three reinitializations. Heat at 17 nodes accepts two of three.
The other listed cases accept all three. These bounded tests cover
acceptance and rejection with fixed active cells.

[Reinitialization logs](../docs/assets/data/analytic-reinit-20261224/)
record the native trial objectives and area errors.
