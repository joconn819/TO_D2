# Regional Poisson ratios in assembled 3D elasticity

Generated 3D cantilevers support distinct isotropic Young's moduli and
Poisson ratios in design and fixed-solid regions. The assembled operator
combines the shear and volumetric element matrices using each cell's
constitutive coefficients. Compliance sensitivities use the same matrix.
The default material applies to unassigned cells and keep-outs.

OC and MMA are supported with assembled operators. Regional solid Q1
reanalysis preserves the material assignments. The
[portable Q1 path](portable-variable-poisson.md) also supports variable ratios.
CPU matrix-free operators, imported meshes and regional stress responses
remain outside this path.

The [8×8×8 case](../cases/elasticity-variable-poisson-3d.json) uses ratios
0.15, 0.30 and 0.40. Independent Q1 final-density and solid checks cover
the short optimization runs. Results and executable hashes are in the
[archive](../docs/assets/data/elasticity-variable-poisson-3d-20261221/).

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  build/reference-venv/bin/python tests/check_variable_poisson_3d.py \
  --executable "$PWD/build/repo-serial/projection-bin/topd2" --backend serial
```

Repeat with the CUDA-enabled build and backend for design-kernel parity.
