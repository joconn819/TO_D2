# Stage 2.C.3 iterative solver coverage

The [solver archive](../docs/assets/data/c3-solvers-20261215/README.md)
records 26 valid iterative solver/operator combinations on the large grids.
The initial generic elasticity operator evaluated FEValues in every
matrix-vector product. Three probes exceeded the screen budget. Q1 elasticity
now uses deal.II matrix-free evaluation with cellwise modulus in 2D and 3D.
Q2 retains the general implementation.

The serialized Release build and 14 focused CTest checks passed, including
assembled/matrix-free history parity in both dimensions and Q2 checks.
The four repeated Q1 probes matched assembled final objectives within 1e−10
relative. Successful original screen results also matched their assembled
references within 9.48e−11.

At 20 updates, 2D and 3D CG-Jacobi completed in 582 and 198 s. The 3D
unpreconditioned CG retry completed in 1,102 s. The 2D plain-CG case failed
at 6,000 and 30,000 iterations; the latter took 1,810 s and reported an
absolute residual of 2.54e−10. It remains unqualified for this case.
All completed 20-update runs passed the 1e−8 true-residual gate. These
fixed-budget runs do not establish convergence. See the archive for
reproduction and the failed and time-censored attempts.
