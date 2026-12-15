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

The fixture uses fixed geometric regions and a direct solve. Case integration,
reoptimized geometry comparisons and 3D policies remain open.
