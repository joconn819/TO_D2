# Portable regional Poisson ratios

Generated 2D plane-strain and 3D elasticity can use distinct regional
Poisson ratios with the portable Q1 operator. Each cell has its own
isotropic constitutive coefficients. The state operator, Jacobi diagonal
and energy evaluation use the same coefficients. Uniform-material cases
retain the scalar coefficient path.

The 2D OC, MMA and GCMMA cases and 3D OC and MMA cases are checked against
assembled controls and independent Q1 compliance. OC also checks the
realized solid. These are small integration checks. CPU matrix-free
operators and regional stress constraints remain unsupported for variable
Poisson ratios.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 DEAL_II_NUM_THREADS=1 KOKKOS_NUM_THREADS=1
for dimension in 2 3; do
  build/reference-venv/bin/python tests/check_variable_poisson_${dimension}d.py \
    --executable "$PWD/build/repo-serial/projection-bin/topd2" \
    --backend serial --operator matrix_free_portable
done
```

Repeat with the CUDA build and `--backend cuda`. The
[verification archive](../docs/assets/data/portable-variable-poisson-20261221/)
records both backends and executable hashes.
