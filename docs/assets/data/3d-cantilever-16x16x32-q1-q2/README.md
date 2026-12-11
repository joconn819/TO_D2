# 16×16×32 equal-DoF 3D cantilever rung

Four sequential CPU Serial fixed-density cases plus one CUDA Kokkos-design-backend Q2 matrix-free parity run compare assembled direct and generic matrix-free CG-Jacobi for Q1 16×16×32 and Q2 8×8×16. Each case uses uniform density 0.4 and the centered 0.20×0.20 patch from the optimized 16×16×32 cantilever, giving the same −0.04 resultant. Each run used one thread and an 8 GiB process virtual-memory cap. The archives include case and resolved settings, density VTU, optimization summary, history, state-solver trace, phase timings, and GNU time resource record.

The 1024-cell Q2 direct solve is the largest newly qualified direct-Q2 case: it peaked at 791,040 KiB. The Q1 direct case at the same total DoFs peaked at 1,056,444 KiB. These measurements support the matching 1024-cell Q2 direct preflight cap; larger direct Q2 meshes remain unqualified.

See [`summary.csv`](summary.csv), [`summary.json`](summary.json), and the [benchmark report](../../../../benchmarks/3d-cantilever-16x16x32-q1-q2.md).

The CUDA-design-backend Q2 smoke has its own archive under [`cuda-q2-matrix-free/`](cuda-q2-matrix-free/). deal.II assembled and matrix-free PDE solves remain host-side; this run checks the selectable Kokkos backend and response parity, not GPU PDE execution.
