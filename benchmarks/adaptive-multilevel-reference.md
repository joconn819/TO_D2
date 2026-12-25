# Bounded multilevel adaptive reference

An independent 2D Q1 quadtree study tests three successive refinement
rounds on a fixed 4×4 coefficient field, then continues to the uniform
32×32 space. Each round refines the highest
quarter of leaves by an interior hierarchical tent residual energy.
Hanging vertices are constrained by edge interpolation. All spaces are
embedded in the same 32×32 uniform Q1 reference with identical coefficients,
loads and left boundary conditions. The elasticity model is plane strain.

The study checks interpolation of 1, x, y and xy, the Galerkin residual,
the compliance/energy identity, and nonincreasing nested error. It also
solves the uniform ladder for comparison. Errors below are squared energy
norms relative to the finite reference.

| Field | Initial error | Adaptive error after three rounds | Adaptive free DoFs | 8×8 uniform error | Uniform free DoFs |
|---|---:|---:|---:|---:|---:|
| Uniform heat | 0.005127 | 0.001123 | 86 | 0.001221 | 72 |
| Uniform elasticity | 0.437474 | 0.147264 | 160 | 0.138441 | 144 |
| Inclusion heat | 0.010802 | 0.002565 | 84 | 0.003013 | 72 |
| Inclusion elasticity | 0.886687 | 0.466346 | 148 | 0.365832 | 144 |

The adaptive errors decrease in all four fixtures. All four reach the
uniform reference in 8–9 rounds, with squared energy errors below 5e−26.
This finite-space result follows from eventually refining every cell and
does not establish an asymptotic rate. The inclusion elasticity
case is worse than the nearby uniform rung at a slightly higher DoF count.
The reference is a research check with a global fine matrix available for
scoring. It does not establish a continuum error bound, an efficient
production estimator, 3D convergence, or convergence of optimized designs.
The native one-level selector remains a separate implementation.

[Full results](../docs/assets/data/adaptive-multilevel-20261224/summary.json)

```sh
ulimit -v 4194304
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 build/reference-venv/bin/python \
  benchmarks/adaptive_multilevel_reference.py --output /tmp/adaptive-multilevel.json
```
