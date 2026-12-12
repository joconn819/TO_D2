# Displacement-constraint independent-reference archive

This archive reuses the existing 12-update CPU Serial case output and adds a standalone NumPy/SciPy Q1 plane-strain response check. It contains the input/resolved case, application history and summary, linear-solve trace and timing, final VTU density, and independent metrics.

The independent analysis checks both the application’s effective whole-row load (25% of the right face at 16×8) and the literal 20% patch in the case. The application comparison agrees to about 1e-8 relative on the final Float32 density. Exact-patch results differ materially because the application currently loads whole selected rows.

See `benchmarks/displacement-constraint-reference.md` and run `benchmarks/displacement_constraint_reference.py` to reproduce the independent results. No TO_D2 optimization was launched for this archive.
