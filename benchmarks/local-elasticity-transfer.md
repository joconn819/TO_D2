# Local elasticity transfer

The 2D plane-strain fixture uses a fixed rectangular design grid, physical
density-filter radius, fixed material roles, a left clamp and uniform vertical
traction on the right edge. Coarse, local Q1, selected hp, uniform Q1 and global
Q2 analysis meshes share the same design variables and volume constraint.

On a nonuniform 6×4 design, compliance is 516.986 on coarse Q1, 519.055 on
local Q1, 519.347 on selected hp and 569.101 on uniform Q1. The hp mesh uses
162 DoFs versus 234 for uniform Q1. Its response differs by 8.74%, so this
fixture does not establish mesh convergence. The hp filtered-gradient
relative error is 6.40e−8 and the volume-gradient absolute error is 2.81e−12.
The load length and resultant are preserved across policies.

The [reference measurements](../docs/assets/data/local-elasticity-transfer-20261215/reference.json)
come from the focused test. Run it with

```sh
python3 tools/cmake_build.py build/repo-serial --parallel 1 --target test_local_elasticity_transfer
ctest --test-dir build/repo-serial -R '^local_elasticity_transfer$' --output-on-failure --parallel 1
```

## Case and geometry comparison

The case runner now supports the 2D plane-strain path with a left clamp and
right traction. The checkpoint test crosses a refinement transition and
reproduces the uninterrupted artifacts. The update uses the same bounded
projected-gradient procedure as the local heat case.

On the 8×8 case, evaluating the uniform policy's final design on each mesh
gives 332.968 for hp and 346.850 for uniform Q1. The difference is 4.00%
with 386 versus 578 DoFs. The separately optimized designs all fail
connectivity at threshold 0.5. At 0.3 all five produce valid solids after
four attachment cells are added. The hp and uniform masks have intersection
over union 0.947. Their areas are 1.75 and 1.71875 on a domain of area 2,
so this threshold does not meet the 0.4 density-volume target.

The [comparison](../docs/assets/data/local-elasticity-policy-comparison-20261215/summary.json)
and [threshold sweep](../docs/assets/data/local-elasticity-policy-comparison-20261215/threshold-sweep.json)
retain the failures and successful geometry checks. Reproduce them with

```sh
ulimit -v 4194304
python3 tools/compare_local_policies.py --case cases/local-elasticity-policy-comparison.json --executable build/repo-serial/verified-bin/topd2 --output /tmp/local-elasticity
python3 tools/sweep_local_realizations.py --case cases/local-elasticity-policy-comparison.json --results /tmp/local-elasticity --thresholds .5 .45 .4 .35 .3 .25 .2
python3 tools/compare_local_policies.py --case cases/local-elasticity-policy-comparison.json --executable build/repo-serial/verified-bin/topd2 --output /tmp/local-elasticity --reuse-results --threshold .3
```

The fixed geometric regions and direct solves remain limited to the
supported rectangular cases. The 3D policies remain open.
