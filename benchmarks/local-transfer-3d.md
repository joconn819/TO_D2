# Local analysis refinement in three dimensions

The 3D heat and elasticity fixtures keep one structured design grid and a
physical-radius density filter while changing the analysis mesh. Coarse Q1,
locally refined Q1, uniform Q1, global Q2 and selected hp policies are
available. Local refinement selects the upper-right octant. The hp policy
uses Q2 in the upper eighth of the box after local refinement. Hanging-node
constraints are assembled by deal.II. Heat uses a uniform source and a left
sink. Elasticity uses a left clamp and vertical traction on the right face.

The direct-solve pilots are limited to 216 design cells. The case runner
retains the design variables across analysis transitions and verifies
checkpoint identity on replay. The fixed material roles stay on their
original design cells. Both models use SIMP with exponent 3 and a positive
material floor.

## Heat policy comparison

The 6³ heat case evaluates the final uniform-policy design on all five
analysis meshes. Selected hp uses 901 DoFs and gives compliance 3.06338,
1.85% below the 2,197-DoF uniform Q1 result of 3.12126. Global Q2 gives
3.14509. All residuals are below 3e−14.

The policies are also optimized separately for 18 updates. At threshold
0.5 the hp and uniform voxel masks match exactly, with realized volume
0.33796 on a unit box. This differs from the 0.4 design-volume target.
At threshold 0.45 their intersection over union is 0.9798. The threshold
sweep records the other volumes and attachments. These are bounded
comparisons with fixed regions, not a mesh-convergence qualification.

[Raw heat results](../docs/assets/data/local-heat-3d-policy-comparison-20261215/summary.json)
and [threshold sweep](../docs/assets/data/local-heat-3d-policy-comparison-20261215/threshold-sweep.json)
retain the case and executable hashes, histories, densities, masks and STLs.

Reproduce the heat comparison with

```sh
ulimit -v 4194304
export OMP_NUM_THREADS=1 DEAL_II_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 KOKKOS_NUM_THREADS=1
python3 tools/compare_local_policies.py --case cases/local-heat-policy-comparison-3d.json --executable build/repo-serial/verified-bin/topd2 --output /tmp/local-heat-3d
python3 tools/sweep_local_realizations.py --case cases/local-heat-policy-comparison-3d.json --results /tmp/local-heat-3d --thresholds .5 .45 .4 .35 .3
```

## Elasticity policy comparison

The 6×4×4 elasticity case evaluates the final uniform-policy design on
all five meshes. Selected hp gives compliance 308.992 versus 330.672 for
uniform Q1, a 6.56% difference, with 1,359 versus 3,159 DoFs. The load
is integrated over the complete right face. All residuals are below 3e−13.
The hp response therefore remains noticeably below the uniform result.

All five independently optimized fields fail face connectivity at thresholds
0.5, 0.45 and 0.4 after boundary attachments. At 0.35 the hp and uniform
solids are connected, with intersection over union 0.9868. Their volumes
are 1.5833 and 1.5625 on a domain of volume 2, well above the 0.4 target
fraction. No threshold in the sweep establishes a volume-qualified design.

[Raw elasticity results](../docs/assets/data/local-elasticity-3d-policy-comparison-20261215/summary.json)
and [threshold sweep](../docs/assets/data/local-elasticity-3d-policy-comparison-20261215/threshold-sweep.json)
preserve the comparisons and failures. Reproduce with

```sh
ulimit -v 4194304
export OMP_NUM_THREADS=1 DEAL_II_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 KOKKOS_NUM_THREADS=1
python3 tools/compare_local_policies.py --case cases/local-elasticity-policy-comparison-3d.json --executable build/repo-serial/verified-bin/topd2 --output /tmp/local-elasticity-3d
python3 tools/sweep_local_realizations.py --case cases/local-elasticity-policy-comparison-3d.json --results /tmp/local-elasticity-3d --thresholds .5 .45 .4 .35 .3 .25 .2
python3 tools/compare_local_policies.py --case cases/local-elasticity-policy-comparison-3d.json --executable build/repo-serial/verified-bin/topd2 --output /tmp/local-elasticity-3d --reuse-results --threshold .35
```
