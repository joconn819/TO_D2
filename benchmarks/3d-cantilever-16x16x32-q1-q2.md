# 16×16×32 3D cantilever Q1/Q2 reference rung

## Scope

This fixed-density reference rung verifies the requested 16×16×32 cantilever scale with both element orders and both assembled-direct and matrix-free iterative solver paths. It is an internal numerical verification, not a literature reproduction or convergence certificate.

Q1 uses a 16×16×32 grid; Q2 uses 8×8×16 cells. Both have the same tensor-product nodes and 28,611 global displacement DoFs: 1,683 clamped DoFs and 26,928 free DoFs. Uniform density is 0.4 on a 2×1×1 domain, with E=1 and ν=0.3. The free-face vertical traction is −1 over the centered 0.20×0.20 physical patch, integrated exactly over clipped face intersections for a −0.04 resultant. This matches the load in the optimized [16×16×32 realization case](../cases/elasticity-cantilever-16x16x32-realization.json).

## Results

| Order | Cells | Solver/operator | Compliance | Direct parity | Iterations | True residual | Wall time | Peak RSS |
|---|---:|---|---:|---:|---:|---:|---:|---:|
| Q1 | 16×16×32 | SparseDirectUMFPACK / assembled | 0.978779946126 | reference | 1 | 3.58e-13 | 11.10 s | 1,056,444 KiB |
| Q1 | 16×16×32 | CGJacobi / matrix_free | 0.978779946128 | 1.78e-12 relative | 364 | 9.70e-11 | 12.04 s | 74,932 KiB |
| Q2 | 8×8×16 | SparseDirectUMFPACK / assembled | 0.994512490460 | reference | 1 | 8.49e-13 | 11.06 s | 791,040 KiB |
| Q2 | 8×8×16 | CGJacobi / matrix_free | 0.994512490460 | 2.56e-14 relative | 430 | 9.28e-11 | 20.22 s | 65,316 KiB |

All runs are CPU Serial, one thread, and process-capped at 8 GiB. Matrix-free CG-Jacobi lowers peak RSS by more than 92% at this size, with a runtime cost for Q2. All four states satisfy a 1e-10 true-residual gate. The Q1/Q2 response difference is about 1.61% at equal global DoFs; these are different approximation spaces, and one equal-DoF pair does not determine asymptotic order accuracy.

## CUDA Kokkos design-backend parity

A fifth Q2 8×8×16 matrix-free CG-Jacobi run selected the CUDA Kokkos backend. It returned compliance 0.9945124904595365, 430 iterations, and a 9.27e-11 true residual, matching the Serial matrix-free response within 2.01e-15 relative. Wall time was 20.85 s and peak host RSS was 286,404 KiB. The deal.II assembled and matrix-free PDE solve remains host-side; this run exercises CUDA design operations and backend selection, not GPU PDE execution. GPU device allocation is not included in host RSS.

## Measured Q2 direct limit

The Q2 direct 8×8×16 case has 1,024 cells and 28,611 global DoFs, and completed at 791,040 KiB peak RSS. The Q1 direct 16×16×32 case at the same DoF count peaked at 1,056,444 KiB. Based on this sequential measurement, both Python case preflight and the compiled CLI now allow up to 1,024 cells for 3D direct Q2 (up from 512); tests still reject larger direct-Q2 requests before allocation. Do not infer a safe limit beyond these measured cases. Every run here stayed far below the 8 GiB process cap.

## Reproduction and archive

Run each input sequentially with `python3 tools/topd2.py run cases/<case>.json --executable build/repo-serial/topd2 --backend serial`. CPU inputs are `cases/elasticity-3d-q{1,2}-16x16x32-{direct,matrix-free}-fixed-reference.json`; the CUDA-design-backend parity input is `cases/elasticity-3d-q2-16x16x32-cuda-fixed-reference.json`. Per-case run products and resource records are under [`docs/assets/data/3d-cantilever-16x16x32-q1-q2/`](../docs/assets/data/3d-cantilever-16x16x32-q1-q2/).
