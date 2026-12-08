# Q2 assembled 3D heat smoke case

This 4×3×2 volume-to-sink heat case selects `discretization.polynomial_degree: 2`, assembled operators, and sparse direct solves. It completed three updates on CPU Serial and CUDA design-kernel backends. Thermal compliance decreases from 5.133259414 to 3.335840572 at volume fraction 0.400000; the maximum absolute CPU/CUDA objective, volume, or design-change history difference is 1.776e-15. The unconstrained scalar Q2 grid has 315 degrees of freedom.

This verifies 3D Q2 assembly wiring and backend parity, not convergence, mesh accuracy, or performance. Q1 remains the default. Current Q2 3D support is limited to assembled heat volume-to-sink optimization; 3D elasticity and matrix-free Q2 remain unsupported. Finite-element assembly and state solves run on the CPU for both backends.

The `serial/` and `cuda/` folders preserve histories, solve traces, timing summaries, density VTUs, resolved cases, and optimization summaries. The source case is `case.json`.
