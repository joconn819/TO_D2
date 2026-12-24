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

## Bilinear area derivative reference

The [bilinear area utility](../Geometry/BilinearCutAreaGradient2D.hpp)
integrates the zero-contour derivative by slicing the Q1 interpolant.
It rejects a zero-contour saddle and strict nodal zeros. The gradient
uses the contour integral of `-N_i / |grad phi|`. The test covers
straight, curved and resolved saddle cells, scale invariance and
centered differences.

At 17 nodes the analytic-contour area differs from native quadrature
by 7.13e−7 for heat and 2.42e−6 for elasticity. The largest nodal
area-gradient differences are 4.39e−5 and 9.87e−5. These differences
limit substitution for the numerical derivative of the native
quadrature. The utility differentiates the bilinear geometric area.
[Focused logs](../docs/assets/data/bilinear-area-gradient-20261224/)
record the checks.

## Bilinear Q1 volume-energy directions

The [volume-energy utility](../Geometry/BilinearCutQ1VolumeGradient2D.hpp)
integrates the fixed-state heat or plane-stress elastic energy on the
bilinear zero contour. The weighted integral derivative uses the same
contour slicing as the area utility. An independent volume integration
and centered differences verify all four nodal directions to 1.19e−9
maximum absolute error for the tested cell.

This covers the volume stiffness contribution. Nitsche boundary terms,
load variation and native quadrature differentiation require separate
checks before a complete analytic compliance gradient is available.
[Both build logs](../docs/assets/data/bilinear-q1-volume-gradient-20261224/)
record the tests.

## Bilinear Nitsche and compliance directions

The [boundary utility](../Geometry/BilinearCutBoundaryGradient2D.hpp)
differentiates moving contour endpoints, physical length, normal and
fixed-state Q1 traces using forward derivatives. Heat and plane-stress
elastic Nitsche energies are checked against independent contour
integration and centered differences, including a cell-edge crossing.
The maximum absolute error is 7.85e−10 in the tested cases.

The [local compliance utility](../Geometry/BilinearCutQ1ComplianceGradient2D.hpp)
combines the volume load, volume stiffness and homogeneous symmetric
Nitsche directions as `2 u^T db - u^T dA u`. A fixed full-face
ghost operator contributes zero. Its constant-state source terms are
checked separately. The continuum bilinear contour and native numerical
quadrature still have different discretizations. Changing ghost faces
and nonhomogeneous data remain open.
[Focused logs](../docs/assets/data/bilinear-boundary-gradient-20261224/)
record both builds.

## Solved bilinear compliance check

Independently assembled curved-cut Q1 cells verify the combined
heat and plane-stress compliance gradients. The test re-solves the
systems at each perturbed node. A two-cell check also verifies shared-node
scattering of the [global gradients](../Geometry/BilinearCutQ1ComplianceGradient2D.hpp).
The maximum absolute discrepancy is
1.40e−10. The cell uses constant volume loads, homogeneous symmetric
Nitsche conditions and a resolved bilinear contour.

This verifies the bilinear-contour formulation. Native deal.II
quadrature and changing ghost faces still require separate validation.
[The four focused tests](../docs/assets/data/bilinear-compliance-gradient-20261224/)
pass on both builds.

## Heat bilinear versus native gradient screen

The `compare` mode samples the native Q1 state onto grid nodes and
compares the bilinear-contour compliance gradient with centered native
operator-adjoint differences. It uses the same constant conductivity,
source and Nitsche coefficient. Fixed ghost faces have zero direction.

At 17, 25 and 33 nodes the maximum gradient gaps divided by the maximum
native gradient are 1.64%, 1.10% and 1.11%. Both builds agree on the
screen. This is a measured discrepancy between continuum-contour
integration and native quadrature. The screen does not qualify the
analytic gradient as an exact derivative of the native assembly.
[Logs](../docs/assets/data/native-bilinear-heat-20261224/) record the
three resolutions and the 5% screening limit.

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
