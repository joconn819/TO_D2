# Regional Poisson ratios in assembled 2D elasticity

Generated plane-strain cantilevers can assign distinct Young's moduli and
Poisson ratios to design and fixed-solid regions. Each cell uses its own
isotropic constitutive tensor in stiffness assembly and compliance
sensitivities. The default material remains active in unassigned cells and
keep-outs. Regional solid reanalysis uses the same assignments.

The assembled path supports OC, MMA or GCMMA. The
[portable Q1 operator](portable-variable-poisson.md) also supports variable
ratios. CPU matrix-free operators and regional stress responses remain guarded.
[3D assembled cases](variable-poisson-3d.md) also support variable ratios.
Imported meshes and plane stress are outside this path.

The [8×8 case](../cases/elasticity-variable-poisson-2d.json) uses ratios 0.15,
0.30 and 0.40. Independent Q1 final-density comparisons cover all three
optimizers. The planar solid is checked against a second Q1 assembly. The
short runs establish integration and response agreement.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  build/reference-venv/bin/python tests/check_variable_poisson_2d.py \
  --executable "$PWD/build/repo-serial/projection-bin/topd2" --backend serial
```

Repeat using the CUDA-enabled build and backend for design-kernel parity.
