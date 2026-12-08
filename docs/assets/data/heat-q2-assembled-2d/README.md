# Q2 assembled 2D heat smoke case

This 8×6, four-update volume-to-sink heat case selects `discretization.polynomial_degree: 2`. It completed with assembled sparse direct state solves on CPU Serial and CUDA design-kernel backends. The thermal-compliance history is identical across backends, decreasing from 5.1332594144 to 3.2144977505 at volume fraction 0.4.

This is integration evidence for the Q2 case path and backend parity, not a convergence or performance study. The case uses 221 unconstrained scalar Q2 degrees of freedom. Current Q2 support is restricted to assembled 2D volume-to-sink heat. Q1 remains the default; Q2 elasticity, 3D, matrix-free operators, and mesh-transfer workflows remain planned.

The `serial/` and `cuda/` directories preserve histories, solve traces, timing summaries, density VTUs, resolved cases, and optimization summaries. The source case is included as `case.json`.
