# Assembled Q2 3D elasticity scale run

This 8×6×4 cantilever uses assembled Q2 elements, sparse direct solves, SIMP with penalty 3, and a centered 20%×20% load patch. It completed eight optimization updates on both CPU Serial and CUDA design-kernel backends under an 8 GiB per-process virtual-memory cap. Compliance decreased from 4.231789 to 0.724327 at volume fraction 0.400; the maximum absolute CPU/CUDA history difference is 2.314e-13. The tensor-product mesh has 5,967 unconstrained displacement degrees of freedom.

A Q2 multi-load directional finite-difference check passed on both backends with relative error 4.06e-8. The CPU process used 11.43 s wall time and peaked at 389.4 MiB host RSS. The CUDA-backend process used 11.50 s and peaked at 396.5 MiB host RSS. These are short fixed-budget scale measurements, not converged topology or mesh-convergence results. Finite-element assembly and sparse state solves remain CPU work for both backends; host RSS does not measure CUDA device memory.

See `manifest.json` for metrics and links to per-backend histories, solver traces, density VTUs, and GNU time reports. The smaller 4×3×2 case remains the automated CPU/CUDA regression test.
