# Production portable operators and switch checks

Generated Q1 cantilever elasticity now uses the same portable elasticity
operator previously used for imported meshes. It supports 2D plane strain
and 3D with CG or CG-Jacobi. Compliance-only evaluations compute unit
energies on the execution space. Stress and displacement responses still
use the host. This path does not qualify device-resident stress or response
adjoints.

Small 2D and 3D cantilevers on Serial and CUDA agree with assembled direct
references within 6.9e−11 relative compliance. The exported Float32 density
fields agree at the saved precision. A separate production screen checks
heat and elasticity in both dimensions with default OC, RAMP continuation
with MMA, and robust projection with phase-field regularization and MMA.
All 12 stacks pass against assembled direct references on both backends.
The largest objective gap is 5.2e−11 relative and the largest exported
density gap is 2.99e−8. These are three-update integration checks, not a
complete switch matrix or convergence study.

The elasticity starter now declares plane strain explicitly. The generated
cantilever solver uses plane strain; its earlier starter declaration of
plane stress did not change the computed operator. Generated 2D cases reject
plane stress before solving. Supported Gmsh cases retain plane stress.

## Reproduce

```sh
python3 tests/check_portable_elasticity_cases.py \
  --executable build/repo-serial/projection-bin/topd2 --backend serial
python3 tests/check_production_portable_switches.py \
  --executable build/repo-serial/projection-bin/topd2 --backend serial
```

Repeat with the CUDA build and `--backend cuda` using the repository's CUDA
library path. The [evidence](../docs/assets/data/production-portable-switches-20261220/)
contains the numerical comparison summaries.
