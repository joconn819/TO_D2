# Worst-case heat load aggregation and case-specific sinks

The 2D and 3D integrations minimize the maximum thermal compliance across two named additive heat-source cases. Each case may override the shared top-level cold sink with an `x_min` patch; cases without an override inherit the shared sink. The selected maximum response and its matching sensitivity drive each update; exact ties select the first case in declaration order. Case weights remain positive and normalized for input compatibility but are ignored in worst-case mode.

Serial and CUDA design-kernel runs were checked against the reported maximum response, finite-difference gradients, case-specific sink effects, and backend parity. These fixed-budget cases are integration checks, not converged designs or academic benchmark reproductions.

See `manifest.json` for parity deltas and test coverage, plus each dimension’s case JSON, resolved settings, optimization summaries, histories, and density VTUs.
