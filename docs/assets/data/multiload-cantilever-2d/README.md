# Corrected two-load cantilever artifacts

This is the 24×12 Q1 plane-strain smoke case after the application began integrating the exact clipped center-20% traction patches. Each load resultant is −0.2. The 20-update OC run stops at its iteration limit and is not convergence evidence.

The independent NumPy/SciPy reference checks the initial and exported optimized density fields, separate load responses, the weighted response, free residual, support reaction, and exact force resultant. See [the benchmark report](../../../../benchmarks/multiload-cantilever-reference-2d.md).
