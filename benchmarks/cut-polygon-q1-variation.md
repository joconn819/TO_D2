# Q1 cut-polygon volume stiffness directions

The [geometry integral direction](cut-cell-variation.md) now supplies
volume stiffness derivatives for scalar Q1 heat and plane-stress Q1
elasticity on straight cut polygons. The background basis and material
coefficients stay fixed. The elasticity degrees of freedom are
interleaved by node in counterclockwise corner order.

The test compares both matrices with centered differences of independent
triangle-quadrature assembly. The [Serial](../docs/assets/data/cut-q1-variation-20261224/serial-ctest.log)
and [CUDA-build](../docs/assets/data/cut-q1-variation-20261224/cuda-ctest.log)
checks pass. The test also checks the scalar constant-field null mode.

This utility covers the volume term on polygonal geometry. The existing
implicit PDE operator uses separate cut quadrature, Nitsche terms and
ghost penalties. Matching derivatives for those terms and a full PDE
adjoint remain open.

```sh
python3 tools/cmake_build.py BUILD --target test_cut_polygon_q1_variation2d --parallel 1
ctest --test-dir BUILD -R '^cut_polygon_q1_variation2d$' --output-on-failure
```

## Scalar Nitsche boundary direction

The scalar polygon Nitsche derivative includes moving basis values and
gradients, the straight-segment normal, and segment measure. The
penalty coefficient is held fixed in physical units. A centered
difference of independently assembled boundary matrices verifies the
direction on the tested cell. The normal here is perpendicular to the
straight polygon edge. The native implicit operator has its own normal
and quadrature conventions.

[Serial](../docs/assets/data/cut-nitsche-variation-20261224/serial-ctest.log)
and [CUDA-build](../docs/assets/data/cut-nitsche-variation-20261224/cuda-ctest.log)
checks pass.

## Plane-stress Nitsche boundary direction

The vector boundary direction differentiates the elastic traction,
test and trial basis values, normal and measure for a fixed material
and penalty. Centered differences of the independently assembled
polygon boundary matrix pass on both builds.

[Serial](../docs/assets/data/cut-elastic-nitsche-20261224/serial-ctest.log)
and [CUDA-build](../docs/assets/data/cut-elastic-nitsche-20261224/cuda-ctest.log)
checks record the result.

## Scalar polygon compliance adjoint

A single-cell scalar solve combines polygon volume stiffness, homogeneous
Nitsche terms and a constant volume source. Its compliance direction
uses 2 uᵀ db − uᵀ dA u. The test compares this direction with centered
differences of independently solved polygon systems. The load derivative
is included. This fixture has no ghost penalty and uses a fixed
background basis.

[Serial](../docs/assets/data/cut-polygon-adjoint-20261224/serial-ctest.log)
and [CUDA-build](../docs/assets/data/cut-polygon-adjoint-20261224/cuda-ctest.log)
checks pass.

## Two-cell heat adjoint with fixed ghost face

A two-cell polygon heat solve includes a full-background-face jump
penalty. The active cells and ghost face stay fixed under the tested
perturbation, so the fixed-coefficient face matrix has zero derivative.
The assembled compliance direction agrees with centered differences.
This checks the polygon discretization under fixed face selection.
Changes to the active set or penalty require separate treatment.

[Serial](../docs/assets/data/cut-heat-ghost-adjoint-20261224/serial-ctest.log)
and [CUDA-build](../docs/assets/data/cut-heat-ghost-adjoint-20261224/cuda-ctest.log)
checks pass.

## Two-cell elastic adjoint with fixed ghost face

The plane-stress polygon solve uses a vertical volume load, symmetric
elastic Nitsche terms and a componentwise full-face jump penalty.
The assembled compliance direction includes the volume-load variation.
The fixed face and coefficients give a zero ghost-matrix direction.
Centered differences pass on both builds.

[Serial](../docs/assets/data/cut-elastic-ghost-adjoint-20261224/serial-ctest.log)
and [CUDA-build](../docs/assets/data/cut-elastic-ghost-adjoint-20261224/cuda-ctest.log)
checks record the result. The fixture uses polygon quadrature and
does not replace the native implicit operator.

## Local nodal compliance gradients

The [nodal gradient utility](../Geometry/CutPolygonQ1ComplianceGradient2D.hpp)
contracts each of four nodal stiffness and load directions with the
local state. Heat uses a constant volume source. Elasticity uses a
constant vector body force and plane stress. Both use homogeneous
symmetric Nitsche conditions. The fixed full-face ghost term has zero
direction under unchanged face selection and coefficients.

The global utilities scatter cell contributions into a row-major nodal gradient.
Elastic states use interleaved displacement components. The tests verify
the global scatter against local contractions.

The two-cell tests compare each of six assembled nodal derivatives
against an independently re-solved centered difference. They also
check a nonuniform directional contraction. Both builds pass. This
utility differentiates the straight-polygon discretization. The native
implicit quadrature and changes in active cells remain open.

[Serial](../docs/assets/data/cut-polygon-nodal-20261224/serial-ctest.log)
and [CUDA-build](../docs/assets/data/cut-polygon-nodal-20261224/cuda-ctest.log)
test logs record the checks.

## Area-preserving nodal descent

The [polygon descent utility](../Geometry/CutPolygonAreaDescent2D.hpp)
projects the negative compliance gradient onto the tangent of the
straight-polygon area constraint. A scalar Newton correction along the
initial area gradient restores the finite-step area. An optional mask
holds selected nodes fixed. The utility rejects nodal sign changes and
unresolved geometry. Callers evaluate the PDE objective and can reduce
the step if needed.

Two-cell heat and elastic re-solves both decrease compliance with
zero reported area error at the printed precision. Each test holds one
node fixed. This is a nodal polygon step with fixed ghost selection.
Native implicit evolution and topology changes remain open.

[Run logs](../docs/assets/data/cut-polygon-area-descent-20261224/)
record the focused checks.
