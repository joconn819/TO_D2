# Implicit derivative capabilities

| Path | Available derivatives | Scope |
|---|---|---|
| Fixed-domain heat NAND | Compliance and cut-volume density gradients, filter transpose | Sampled 2D Q1, SIMP, area-weighted filter |
| Fixed-domain heat SAND | Sparse state Jacobian, cell stiffness density blocks, cut-volume gradient | Dense SQP, at most 512 active cells, homogeneous Dirichlet data |
| Fixed-domain elastic NAND | Compliance and cut-volume density gradients, filter transpose, and cut-volume density gradients | Sampled 2D plane strain, bounded reference |
| Fixed-domain elastic SAND | No cut-domain SAND optimizer | The elastic sparse operator export supports shape reference checks |
| Moving heat and elastic interfaces | Analytic bilinear continuum compliance and area gradients, numerical native operator differences | Fixed active cells for descent; guarded redistancing can reject a trial |

The heat SAND variables are cell densities and temperatures. Its
state equality is `A(x)u - b = 0` and its design Jacobian uses the
filtered cell stiffness derivatives applied to the state. Nonzero
prescribed temperatures can make the load density-dependent, so this
SAND path rejects them. A source map may vary in space
independently of density. The cut geometry is fixed during SAND.

The analytic shape gradients approximate the native quadrature
operator. The native finite-difference reference includes the ghost
penalty and Nitsche terms. Neither moving-interface path exposes
shape variables or their derivatives to a SAND optimizer. The elastic
operator export does not provide the full-space density Jacobian blocks.

See the [heat method comparison](implicit-heat-method-comparison.md),
[elastic nested pilot](implicit-elasticity-nested-nand.md) and
[seeded shape checks](seeded-native-shape.md) for measured limits.
