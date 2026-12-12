# 3D cantilever optimized-density reference

## Classification

This is an independently checked, literature-inspired adaptation. The
centered 20% × 20% traction patch, dimensions, material, filter, objective,
and optimizer settings are frozen in
[`elasticity-cantilever-16x16x32-realization.json`](../cases/elasticity-cantilever-16x16x32-realization.json).
The optimized design is a 15-update fixed-budget result; its final move is
still 0.1, so it is not converged and this is not mesh-convergence evidence.

## Independent Q1 reference

`elasticity_3d_q1_reference.py` assembles a separate sparse Q1 hexahedral
operator with NumPy/SciPy, integrates the clipped traction patch, and solves
with Jacobi-preconditioned conjugate gradients. The initial uniform field and
the archived optimized density are checked against the TO_D2 responses.
Both reference runs used CPU execution, one BLAS/OpenMP thread, and a 4 GiB
process cap.

| Field | TO_D2 compliance | Independent compliance | Relative difference | CG iterations | Relative free residual |
|---|---:|---:|---:|---:|---:|
| Uniform initial, density 0.4 | 0.9787799461277437 | 0.9787799461289126 | 1.19e−12 | 364 | 9.82e−11 |
| Optimized final | 0.1457791250287050 | 0.1457791249057316 | 8.44e−10 | 330 | 8.97e−11 |

Both solves contain 28,611 displacement DoFs (26,928 free). The independently
integrated 0.20 × 0.20 patch has area 0.04 and resultant −0.04. The optimized
field mean is 0.40000000005. Relative force and moment imbalances are at most
1.23e−13 and 7.69e−14, respectively. The exact input density file is
identified by SHA-256
`7c231b622ecb0142985017243ed2c5f39fa44656a7eee27c43eae5298e1e7712`.

The independent responses establish state-solver agreement for this saved
field. They do not verify the optimization gradient or convergence, compare
against a published 3D cantilever setup, or establish mesh independence.
Independent Q2 response references and a fixed-physical-filter mesh ladder
remain open.

## Reproduction

Install the optional reference dependencies from
[`reference-requirements.txt`](reference-requirements.txt), then run the two
phases sequentially:

```sh
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  python benchmarks/elasticity_3d_q1_reference.py \
  cases/elasticity-cantilever-16x16x32-realization.json \
  --optimization-summary \
  docs/assets/data/elasticity-cantilever-16x16x32-realization/optimization.json \
  --phase initial

OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  python benchmarks/elasticity_3d_q1_reference.py \
  cases/elasticity-cantilever-16x16x32-realization.json \
  --density-field \
  docs/assets/data/elasticity-cantilever-16x16x32-realization/density.vtu \
  --optimization-summary \
  docs/assets/data/elasticity-cantilever-16x16x32-realization/optimization.json \
  --phase final
```

The machine-readable reference outputs are archived beside the density field
in [`docs/assets/data/elasticity-cantilever-16x16x32-realization/`](../docs/assets/data/elasticity-cantilever-16x16x32-realization/).
