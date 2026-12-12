# Exact center 20% displacement constraint reference

This archive contains the corrected 12-update CPU Serial result for the
16×8 displacement-constrained cantilever. The boundary traction integrates
over the exact centered 20% patch, with resultant vertical force −0.2.

It includes the input and resolved CPU case, CPU and CUDA optimization
histories, response summaries, timings, linear-solve traces, final density
VTUs, and the independent NumPy/SciPy Q1 plane-strain reference. CPU and CUDA
histories match within the backend parity tolerance. The older whole-row 25% load result is
preserved in the sibling `displacement-constraint-independent-reference-pre-fix-25pct`
archive. See `benchmarks/displacement-constraint-reference.md` for values and
the reproduction command.
