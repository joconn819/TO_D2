# Refined two-load cantilever artifacts

This is the 120×60 Q1 plane-strain adaptation using native CPU matrix-free CG-Jacobi, OC, SIMP p=3, target volume 0.4, and the same physical density-filter radius 0.15 as the 24×12 case. Both center-20% traction patches align with 12 rows and have resultant −0.2. The 129th update meets the 0.01 maximum-design-change tolerance.

The independent NumPy/SciPy reference checks the initial and exported optimized fields, separate load responses, the weighted response, force resultant, free residual, and support reaction. This is not a literature reproduction or a mesh-converged topology. See [the benchmark report](../../../../benchmarks/multiload-cantilever-reference-2d.md).
