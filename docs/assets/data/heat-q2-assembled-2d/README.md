# Q2 assembled 2D heat smoke case

This 8×6, four-update volume-to-sink heat case selects `discretization.polynomial_degree: 2`. It completed with assembled sparse direct state solves on CPU Serial and CUDA design-kernel backends. The maximum absolute difference in the CPU/CUDA objective and volume histories is 7.55e-15; thermal compliance decreases from 5.1332594144 to 3.2144977505 at volume fraction 0.4.

This is integration evidence for the Q2 heat path and backend parity, not a convergence or performance study. The case uses 221 unconstrained scalar Q2 degrees of freedom. Q1 remains the default. Q2 is now also available for assembled 2D elasticity cantilever and half-MBB optimization, and for assembled 3D volume-to-sink heat optimization. Q2 elasticity in 3D, matrix-free operators, and mesh-transfer workflows remain planned.

The `serial/` and `cuda/` directories preserve histories, solve traces, timing summaries, density VTUs, resolved cases, and optimization summaries. The source case is included as `case.json`.
