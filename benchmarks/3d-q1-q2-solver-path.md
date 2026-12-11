# 3D Q1/Q2 assembled-direct and matrix-free iterative comparison

## Scope

This compares assembled `SparseDirectUMFPACK` with the generic deal.II `matrix_free` operator and `CGJacobi` on the same eight 3D fixed-density cases from the [Q1/Q2 ladder](3d-q1-q2-fixed-density.md). Cases are run sequentially on CPU Serial with one thread and an 8 GiB per-process cap. Density is uniformly 0.4 and each case takes zero optimization updates. It isolates state-solver and storage behavior; it does not compare optimized designs, solver convergence across changing densities, or GPU PDE solves.

## Results

| Physics | Rung/order | Analysis DoFs | Response (direct / matrix-free CG-Jacobi) | Relative difference | CG iterations | True residual | Wall time (direct / iterative) | Peak RSS (direct / iterative) |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| Elasticity | coarse Q1 | 3,993 | 2.288085100 / 2.288085100 | 2.86e-13 | 137 | 8.19e-11 | 0.51 / 0.93 s | 109.0 / 63.5 MiB |
| Elasticity | coarse Q2 | 3,993 | 2.354098811 / 2.354098811 | 9.95e-13 | 172 | 9.32e-11 | 0.98 / 1.55 s | 119.1 / 63.2 MiB |
| Elasticity | fine Q1 | 14,739 | 2.341955574 / 2.341955574 | 9.30e-13 | 221 | 8.18e-11 | 2.65 / 4.54 s | 371.4 / 68.8 MiB |
| Elasticity | fine Q2 | 14,739 | 2.377005722 / 2.377005722 | 1.52e-12 | 276 | 9.71e-11 | 4.72 / 8.04 s | 394.1 / 63.7 MiB |
| Heat | coarse Q1 | 1,331 | 5.120426266 / 5.120426266 | 6.07e-15 | 10 | 1.12e-14 | 0.26 / 0.26 s | 65.5 / 63.0 MiB |
| Heat | coarse Q2 | 1,331 | 5.133259414 / 5.133259414 | 3.08e-14 | 24 | 4.04e-11 | 0.26 / 0.27 s | 66.1 / 62.2 MiB |
| Heat | fine Q1 | 4,913 | 5.128246466 / 5.128246466 | 1.09e-14 | 16 | 3.30e-14 | 0.40 / 0.36 s | 98.6 / 67.9 MiB |
| Heat | fine Q2 | 4,913 | 5.133259414 / 5.133259414 | 5.90e-14 | 32 | 8.85e-11 | 0.37 / 0.41 s | 98.9 / 63.5 MiB |

All responses match to within 1.53e-12 relative, all iterative true residuals are below 1e-10, and volume stays 0.4 to roundoff. For the largest elasticity pair, matrix-free CG-Jacobi reduces peak RSS from 371/394 MiB to 69/64 MiB, while taking longer at these problem sizes. The heat cases have a smaller memory difference and similar time. This illustrates a resource tradeoff at these modest sizes; it is not a general solver ranking or a claim that Jacobi is an adequate large-scale elasticity preconditioner.

## Interpretation and limitations

The comparison demonstrates response parity for the selected discrete systems, Q1 and Q2 generic matrix-free paths, and a direct/iterative option on all four physics/order combinations. It does not establish optimized-field parity or scale performance. Larger meshes and stronger elasticity preconditioning remain open.

Both the direct and matrix-free paths now integrate the same requested 0.25×0.25 physical traction patch over clipped face intersections. The resultant is −0.0625 on all four meshes; coarse and fine ladders therefore have a consistent physical load footprint. The response ladder still has only two levels and does not establish convergence.

## Reproduction and archive

The eight iterative case inputs are `cases/*3d-matrix-free-fixed-reference.json`. The per-run records and aggregate table are archived under [`docs/assets/data/3d-q1-q2-solver-path/`](../docs/assets/data/3d-q1-q2-solver-path/); direct counterparts are under [`docs/assets/data/3d-q1-q2-fixed-density/`](../docs/assets/data/3d-q1-q2-fixed-density/). Run sequentially with `OMP_NUM_THREADS=1` and the same case runner used for the archived runs. The larger equal-DoF 16×16×32 Q1 / 8×8×16 Q2 rung, including the measured 1,024-cell direct-Q2 limit, is reported separately in [the refined cantilever report](3d-cantilever-16x16x32-q1-q2.md).
