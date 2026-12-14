# Refined ellipse state comparison

[`results.json`](results.json) archives a fixed-density state comparison on the same 128 interior points for three sampled cut-Q1 backgrounds and five conformal P1 triangle meshes. The conformal reference is refined through 64×512 cells. Cut-versus-conformal state RMS decreases from `1.280e−2` (33×29) to `5.080e−4` (129×113); the maximum difference decreases to `8.249e−4`. Both area and compliance also approach the finest conformal values.

Conformal heat input is integrated on the actual polygonal mesh using the same
simplex quadrature as area and compliance. The heat-balance sequence is 11.88%,
6.11%, 3.09%, 1.55%, and 0.779% for 4×32 through 64×512. This removes the
analytic-ellipse versus polygon-area mismatch from the reported discrete heat
balance, while leaving boundary-flux recovery error visible.

This is evidence for this ellipse and fixed material field, not a general error bound or optimization result. See the [full report](../../../../benchmarks/conformal-ellipse-heat-comparison.md) and the [reproduction source](../../../../benchmarks/conformal-ellipse-heat-convergence.cc).
