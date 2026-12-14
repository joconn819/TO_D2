# Refined ellipse state comparison

[`results.json`](results.json) archives a fixed-density state comparison on the same 128 interior points for three sampled cut-Q1 backgrounds and three conformal P1 triangle meshes. The conformal reference is refined through 64×512 cells. Cut-versus-conformal state RMS decreases from `1.280e−2` (33×29) to `5.080e−4` (129×113); the maximum difference decreases to `8.249e−4`. Both area and compliance also approach the finest conformal values.

This is evidence for this ellipse and fixed material field, not a general error bound or optimization result. See the [full report](../../../../benchmarks/conformal-ellipse-heat-comparison.md) and the [reproduction source](../../../../benchmarks/conformal-ellipse-heat-convergence.cc).
