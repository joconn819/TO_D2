# Discrete elasticity shape-direction check

The free-interface elasticity operator can now be exported in sparse rows,
with its load and optional state in matching DoF order. The benchmark
forms centered operator differences and evaluates the compliance adjoint
direction `2 u^T db - u^T dA u`. The assembly includes the clamp Nitsche
terms and ghost stabilization. The load derivative is retained.

The plate has a shifted circular hole and a fourfold nodal perturbation.
The benchmark checks matching active cells and DoF counts and limits the
step to preserve nodal signs. Both builds passed at 65, 81 and 97 nodes
along the long axis with ghost penalties 0, 0.5 and 1. The largest relative
difference against independently solved perturbed compliances was 2.86e-7.
The 129-node case exceeded the existing 12,000 displacement-DoF limit and
was not run further.

The [logs](../docs/assets/data/implicit-elasticity-discrete-shape-20261224/)
also record regression tests of the original elasticity solve and evolution.

```sh
build/repo-serial/projection-bin/implicit_elasticity_interface_evolution discrete 97 0.5
ctest --test-dir build/repo-serial -R '^implicit_elasticity_discrete_shape_direction$' -V
```

This verifies numerical directional derivatives of the assembled operator.
It does not provide analytic nodal gradients or derivatives across topology
changes. The fixture uses uniform material and fixed boundary definitions.
