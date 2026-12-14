# Implicit heat compliance shape derivative

[`results.json`](results.json) records analytic, flux-estimate and centered finite-difference results for three sampled disk resolutions. The row-major level-set-node Hadamard weights are checked against constant and nonuniform outward-speed perturbations.

The centered finite difference agrees with the analytic unit-speed derivative within `3.83e−6` at 513×513, while the recovered-flux nodal prediction is within 1.44%. The latter is a continuum estimate and does not differentiate discrete Nitsche or ghost-penalty terms. See the [benchmark report](../../../../benchmarks/implicit-heat-pde-shape-derivative.md) and [reproduction source](../../../../benchmarks/implicit_heat_circle_shape_derivative.cc).
