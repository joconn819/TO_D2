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

## Nodal operator-adjoint reference

The benchmark's `nodal` mode computes centered operator differences for
nodes adjacent to sign-changing cells. It contracts each difference with
the fixed base state. Nodes outside this band have zero direction under
the fixed active-cell and ghost-face assumptions. Active-cell identity
and operator size are checked for every perturbation.

The 17-node fixture compares the assembled gradient contraction with
the existing nonuniform directional operator difference. This is a
numerical reference and requires two assemblies per affected node.
The reference is capped at 33 nodes on the long axis. It provides
neither analytic quadrature derivatives nor topology-change derivatives.

[Reference outputs and tests](../docs/assets/data/implicit-nodal-reference-20261224/)
record both builds.

## Native area-preserving descent reference

The bounded `descent` mode projects the numerical nodal compliance
direction onto the tangent of the native quadrature area. It corrects
the trial along the initial area gradient and re-solves the state.
The step preserves nodal signs and checks active-cell identity.

At 17 nodes on the long axis, both builds reduce compliance and keep
the absolute area error below 1e−10. This is one small fixed-sign
step using numerical operator derivatives. Analytic native gradients,
reinitialization during evolution and topology changes remain open.

[Focused test logs](../docs/assets/data/implicit-area-descent-20261224/)
record the results.

## Three-step sequence and reinitialization

The `sequence` reference performs three fixed-sign nodal descent steps
with a native-area correction. Each step reassembles the numerical
operator adjoint and solves the state. A subsequent signed-distance
reinitialization is evaluated for area and compliance drift. A uniform
level-set shift restores native quadrature area by bisection. The
corrected trial is accepted when its compliance does not increase and
its area error is below 1e−10.

Both builds pass the 17-node sequence. Uncorrected reinitialization
changes area by about −0.00639 for heat and +0.00680 for elasticity.
The corrected trials pass the area and objective checks. The shift may
cross grid nodes, and this small experiment does not qualify general
topology changes or long-run convergence.

[Sequence test logs](../docs/assets/data/implicit-shape-sequence-20261224/)
record each step and the reinitialization checks.

## Reinitialization at each step

The `evolve` reference attempts signed-distance reinitialization after
each of three numerical descent steps. A uniform shift restores native
area. The trial is accepted only if the active-cell set is unchanged,
area error is below 1e−10 and compliance does not exceed the previous
accepted state. Otherwise the descent step is retained.

The 17-node heat run accepts two reinitializations and rejects the
third. Elasticity accepts all three. Both builds pass. This bounded
reference uses numerical operator derivatives and fixed active cells.
Long-run behavior and topology changes remain open.

[Reinitialized evolution logs](../docs/assets/data/implicit-reinitialized-evolution-20261224/)
record the trial objectives and area errors.

## Higher-order native cut quadrature

The native density solvers accept an optional cut quadrature order from
2 through 8. The default remains 2. The comparison benchmarks use order 6
for the new high-order screen. The analytic gradient integrates the
bilinear continuum contour with the native solved state and homogeneous
Nitsche data. Elasticity uses plane strain. The comparison retains the
native fixed-active-set operator differences, including ghost terms.

At 17, 25 and 33 nodes, order 6 brings the maximum nodal gradient gap
below 0.1% of the largest native component on both builds. The 17-node
step-size sweep also records orders 2 and 4. Low-order elastic differences
become unreliable as the perturbation shrinks. The heat comparison is
less sensitive to the perturbation size but shows a similar benefit from
higher quadrature order. This is a continuum-to-native comparison, and
exact differentiation of the discrete quadrature and changing active
sets remain open.

[Comparison and sensitivity logs](../docs/assets/data/native-bilinear-elastic-20261224/)
record both builds. Use the following commands to reproduce the screen.

```sh
build/repo-serial/projection-bin/implicit_heat_circle_shape_derivative 17 10 0.5 compare 1e-6 /dev/null 6
build/repo-serial/projection-bin/implicit_elasticity_interface_evolution compare 17 0.5 1e-6 6
```

## Analytic contour descent

The `analytic-evolve` benchmark uses the bilinear continuum compliance
and area gradients with the current native state. It projects the
compliance direction onto the area tangent, corrects area using native
quadrature, and independently re-solves the trial. Each of three steps
must reduce native compliance and preserve the initial area within
1e−10. Nodal signs and active cells are held fixed.

Both builds pass at 17, 25 and 33 nodes on the long axis using order-six
cut quadrature. The maximum proposed nodal change is limited to 1e−4
and to one twentieth of the smallest nodal distance from zero.
The test covers a short local descent, without reinitialization or
hole creation. The gradient approximates native quadrature derivatives.

[Logs](../docs/assets/data/analytic-shape-evolution-20261224/) contain
the native objectives and area errors for each step.
