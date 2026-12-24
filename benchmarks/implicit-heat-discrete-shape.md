# Discrete heat shape-direction check

The `discrete` benchmark mode evaluates a directional derivative of the
assembled cut-domain compliance. It uses the base state as the adjoint
for constant source and homogeneous Dirichlet data. The expression is
`2 u^T db - u^T dA u` for `J = b^T A^-1 b`.

The operator and load directions are centered differences of assembled
systems. They include cut quadrature, symmetric Nitsche terms and the
ghost penalty. The comparison independently solves the two perturbed
systems. The benchmark checks that active cells and DoF counts agree and
limits the perturbation to preserve nodal signs.

Both builds passed the 65, 129 and 257 node circle tests with ghost
penalties 0, 0.5 and 1. The largest relative discrepancy was 2.31e-7.
The [logs](../docs/assets/data/implicit-heat-discrete-shape-20261224/)
record each step size and result.

```sh
build/repo-serial/projection-bin/implicit_heat_circle_shape_derivative 129 10 0.5 discrete
ctest --test-dir build/repo-serial -R '^implicit_heat_discrete_shape_direction$' -V
```

This is a directional verification using numerical operator derivatives.
It does not provide an analytic nodal gradient or handle topology changes,
inhomogeneous boundary data, or geometry-dependent density changes.
