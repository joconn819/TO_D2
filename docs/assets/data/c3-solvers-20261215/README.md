# Stage 2.C.3 solver probes

The two-update screen enumerated 26 valid iterative solver/operator choices on the four large grids with two-field density, fixed SIMP and MMA. The initial generic elasticity operator was too slow for the proportional 360 s screen budget in three cases. The Q1 implementation was changed to use deal.II matrix-free evaluation with cellwise modulus. The Q2 reference implementation is unchanged.

| Run | Status | Wall s | Peak RSS MiB | Max true residual |
|---|---|---:|---:|---:|
| screen/c3-solver-elasticity-2d-assembled-CG-automatic | completed | 42.50 | 206.2 | 4.984e-09 |
| screen/c3-solver-elasticity-2d-assembled-CGJacobi-automatic | completed | 36.31 | 206.4 | 4.994e-09 |
| screen/c3-solver-elasticity-2d-assembled-CGSSOR-automatic | completed | 32.94 | 206.3 | 4.91e-09 |
| screen/c3-solver-elasticity-2d-matrix_free-CG-automatic | failed | 556.76 | 125.5 | — |
| screen/c3-solver-elasticity-2d-matrix_free_cpu-CG-automatic | completed | 91.40 | 163.5 | 4.986e-09 |
| screen/c3-solver-elasticity-2d-matrix_free_cpu-CGJacobi-automatic | completed | 61.83 | 166.4 | 4.994e-09 |
| screen/c3-solver-elasticity-2d-matrix_free_cpu-CGMG-automatic | completed | 8.30 | 220.4 | 2.089e-09 |
| screen/c3-solver-elasticity-3d-assembled-CG-automatic | completed | 49.52 | 399.0 | 4.956e-09 |
| screen/c3-solver-elasticity-3d-assembled-CGJacobi-automatic | completed | 42.24 | 398.5 | 4.862e-09 |
| screen/c3-solver-elasticity-3d-assembled-CGSSOR-automatic | completed | 44.78 | 399.0 | 4.38e-09 |
| screen/c3-solver-elasticity-3d-matrix_free-CGJacobi-automatic | completed | 331.46 | 123.8 | 4.793e-09 |
| screen/c3-solver-heat-2d-assembled-CG-automatic | completed | 8.41 | 147.3 | 5.049e-09 |
| screen/c3-solver-heat-2d-assembled-CGJacobi-automatic | completed | 6.69 | 147.1 | 5.114e-09 |
| screen/c3-solver-heat-2d-assembled-CGSSOR-automatic | completed | 6.96 | 147.0 | 4.971e-09 |
| screen/c3-solver-heat-2d-matrix_free-CG-automatic | completed | 173.94 | 133.2 | 5.069e-09 |
| screen/c3-solver-heat-2d-matrix_free-CG-geometric_multigrid | completed | 3.85 | 188.4 | 4.103e-09 |
| screen/c3-solver-heat-2d-matrix_free-CG-jacobi | completed | 96.48 | 132.8 | 5.115e-09 |
| screen/c3-solver-heat-2d-matrix_free-CG-none | completed | 173.49 | 133.2 | 5.069e-09 |
| screen/c3-solver-heat-2d-matrix_free-CGJacobi-automatic | completed | 96.14 | 133.7 | 5.115e-09 |
| screen/c3-solver-heat-3d-assembled-CG-automatic | completed | 4.88 | 143.0 | 4.952e-09 |
| screen/c3-solver-heat-3d-assembled-CGJacobi-automatic | completed | 4.48 | 142.9 | 3.884e-09 |
| screen/c3-solver-heat-3d-assembled-CGSSOR-automatic | completed | 4.73 | 140.4 | 4.915e-09 |
| screen/c3-solver-heat-3d-matrix_free-CG-automatic | completed | 19.07 | 120.3 | 4.952e-09 |
| screen/c3-solver-heat-3d-matrix_free-CGJacobi-automatic | completed | 8.81 | 120.4 | 3.884e-09 |
| q1-fix/c3-solver-elasticity-2d-matrix_free-CG-automatic | completed | 92.50 | 168.5 | 4.986e-09 |
| q1-fix/c3-solver-elasticity-2d-matrix_free-CGJacobi-automatic | completed | 63.33 | 168.8 | 4.994e-09 |
| q1-fix/c3-solver-elasticity-3d-matrix_free-CG-automatic | completed | 36.34 | 174.2 | 4.963e-09 |
| q1-fix/c3-solver-elasticity-3d-matrix_free-CGJacobi-automatic | completed | 28.51 | 176.6 | 4.847e-09 |
| twenty/c3-solver-elasticity-2d-matrix_free-CG-automatic-20 | failed | 139.18 | 167.4 | — |
| twenty/c3-solver-elasticity-2d-matrix_free-CG-automatic-20-retry | failed | 1809.64 | 167.5 | — |
| twenty/c3-solver-elasticity-2d-matrix_free-CGJacobi-automatic-20 | completed | 582.38 | 175.4 | 4.997e-09 |
| twenty/c3-solver-elasticity-3d-matrix_free-CG-automatic-20 | failed | 554.18 | 177.4 | — |
| twenty/c3-solver-elasticity-3d-matrix_free-CG-automatic-20-retry | completed | 1102.40 | 179.2 | 5e-09 |
| twenty/c3-solver-elasticity-3d-matrix_free-CGJacobi-automatic-20 | completed | 198.06 | 178.3 | 4.981e-09 |

The screen cases with no manifest were stopped at 360 s. The first 2D generic CG was manually stopped at 556.76 s. These are censored observations, and no completed response is available. The four Q1-fix probes match assembled final objectives within 1e−10 relative. The 20-update 2D unpreconditioned CG failed at 6,000 and 30,000 iterations; the latter residual was 2.54e−10 absolute. This setting remains unqualified. The 3D CG retry and both CGJacobi runs completed within the 3,600 s gate. All use a 5e−9 requested relative tolerance and a 4 GiB address-space cap.

The original screen ran the prior executable. Manifests record executable hashes and source state. The Q1-fix and twenty runs use the updated executable. The 20-update CG retries raise the iteration cap to 30,000. The archive retains failed attempt logs and successful manifests, histories, resolved cases and timing.

Run inputs from `cases/c3-solvers/` sequentially with `tools/scale_runner.py run CASE --executable build/repo-serial/topd2 --run-id NAME --tier large_cpu --output-dir FRESH/NAME --output-cadence optimization_only --manifest-output FRESH/NAME/scale-manifest.json`. Set `ulimit -v 4194304` and one thread for OMP, OpenBLAS and deal.II. Screen timeout 360 s and 20-update timeout 3,600 s.
