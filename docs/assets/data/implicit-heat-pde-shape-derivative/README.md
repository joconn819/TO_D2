# Implicit heat compliance shape derivative

[`results.json`](results.json) records raw-gradient and Nitsche-consistent Hadamard estimates alongside analytic and centered finite-difference results for three sampled disk resolutions. Row-major level-set-node weights are compared for `1+0.3 cos(θ)` and `1+0.3 cos(4θ)` outward speeds.

At 513×513, the Nitsche-consistent prediction is within `7.07e−6` and `4.55e−6` relative error of centered differences for the two speed modes; the raw-gradient estimate is 1.42% off. Changing Nitsche penalty from 5 to 20 and ghost penalty from 0 to 1 keeps the 129×129 directional relative error below `1.3e−4`. This remains a continuum flux estimate: it does not exactly differentiate cut quadrature or ghost-penalty assembly. See the [benchmark report](../../../../benchmarks/implicit-heat-pde-shape-derivative.md) and [reproduction source](../../../../benchmarks/implicit_heat_circle_shape_derivative.cc).
