# Matched sampled-contour conformal heat reanalysis

This archive compares the uniform-start and transferred-start 129×113
physical-density fields on a shared polygonal conformal mesh extracted from
the sampled cut-domain contour preview. The mesh is globally refined from 234
fan triangles through level 5 (123,553 DoFs). Both fields use the same mesh,
P1 simplex discretization, and order-four simplex quadrature at each rung.

At the finest rung, uniform and transferred compliance are 3.05839129 and
3.09383546. Their respective cut-grid responses are 3.04844136 and 3.07994612.
The conformal to cut response gaps are 0.325% and 0.449%; common-point state
RMS gaps are 0.00516 and 0.00662. The conformal polygon area is 0.968934268888
versus cut quadrature area 0.968980963985 (0.004819% relative difference).

This comparison holds the conformal boundary polygon fixed across fields and
mesh levels. The cut solver uses the bilinear level-set domain with Nitsche
boundary treatment and ghost penalty, while the conformal solver uses strong
Dirichlet data on straight polygon edges. The finest conformal heat-balance
errors are 1.70% and 1.83%, so the result is a matched reference comparison,
not a proof of operator parity or conformal mesh convergence.

Files:

- `comparison.csv`: six refinement levels for both physical-density fields
- `stdout.txt`: concise run record
- `resource.txt`: GNU time resource report
- `stderr.txt`: empty on the successful run

See [`benchmarks/implicit-heat-sampled-conformal-comparison.md`](../../../../benchmarks/implicit-heat-sampled-conformal-comparison.md) for method details and limitations.

The standalone utility rejects non-convex or multi-component contours and
caps this direct-solver refinement ladder at 300,000 triangles.
