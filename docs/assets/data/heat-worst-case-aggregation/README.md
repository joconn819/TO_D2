# Worst-case heat load aggregation

These fixed-budget 2D and 3D integrations minimize the maximum thermal-compliance response among two named additive heat-source cases sharing one design and sink. The active case gradient is used; exact ties select the first case in declaration order. Case weights remain positive and normalized for schema consistency, but are ignored by `worst_case` aggregation.

Serial and CUDA design-kernel runs were checked against the reported max response, finite-difference gradients, and backend parity. These are integration checks, not converged designs or academic benchmark reproductions.

See `manifest.json` for the CPU/CUDA parity deltas and test coverage, plus each dimension’s case JSON, resolved settings, optimization summaries, histories, and density VTUs for reproducible evidence.
