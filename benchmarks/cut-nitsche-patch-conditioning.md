# Conditioning of a two-cell cut patch

Consider two 1D Q1 background cells of width h. The physical interval
ends at (1+ε)h for 0 ≤ ε ≤ 1. The left endpoint is strongly fixed.
The right endpoint uses symmetric Nitsche enforcement with penalty β/h.
A derivative-jump penalty γh is applied at the shared face.
The two remaining nodal unknowns give the matrix hK as the sum of

- the volume matrix with rows (1+ε, −ε) and (−ε, ε)
- the two symmetric Nitsche cross terms using trace (1−ε, ε) and
  outward derivative h⁻¹(−1, 1)
- the boundary penalty β times the trace outer product
- the ghost penalty γ times the outer product of (−2, 1).

For β=10 and γ=0.5, the determinant of hK is
3.5 + 18.5ε + 15ε² and its trace is 15.5 − 22ε + 20ε².
The determinant is at least 3.5 and the trace is at most 15.5 on
the full interval. The leading diagonal entry is positive throughout.
Thus the smallest eigenvalue of hK is at least 3.5/15.5 and the
spectral condition number is at most 15.5²/3.5 = 68.643.
Without the ghost term the limiting zero-cut matrix is indefinite.

This is a bound for this specific fixed-size 1D patch. It does not
establish a mesh-independent bound for the native 2D cut-cell operator,
general geometries, or the SAND system.

Run `python3 benchmarks/cut_nitsche_patch_condition.py` with NumPy to
check the polynomial coefficients against the assembled matrix at 1,001
cut fractions and three cell widths.
