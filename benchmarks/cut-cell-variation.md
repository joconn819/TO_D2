# Fixed-topology cut-cell variations

The geometry utilities differentiate a strict sign-changing edge crossing,
straight-segment length and Gauss-point positions and weights. They also
differentiate the normalized bilinear-field gradient at the moving
segment midpoint, matching the normal used by the cut-cell geometry.
The polygon-area derivative now uses the shared edge calculation.

For edge values p and q, the crossing fraction is p / (p − q).
Its directional derivative is (p dq − q dp) / (p − q)².
The normal derivative projects the gradient variation onto the tangent
plane and divides by the gradient norm.

The [Serial](../docs/assets/data/cut-cell-variation-20261224/serial-ctest.log)
and [CUDA-build](../docs/assets/data/cut-cell-variation-20261224/cuda-ctest.log)
checks pass. Tests compare edge, length and normal derivatives with
centered differences and check Gauss-point motion and scale invariance.

These derivatives require fixed edge crossings and topology. They do not
differentiate nodal contacts, topology changes, cut-volume quadrature,
ghost penalties or PDE assembly. The assembled-operator directional
checks remain the reference for the PDE path.

```sh
python3 tools/cmake_build.py BUILD --target test_cut_cell_variation2d test_polygon_area_derivative2d --parallel 1
ctest --test-dir BUILD -R '^(cut_cell_variation2d|polygon_area_derivative2d)$' --output-on-failure
```

## Cell polygon area

The cell-area direction integrates the oriented straight boundary of each
negative-region polygon, including the cell edges. It supports resolved
saddle connectivity and returns zero direction for wholly inside or
outside cells. The tests compare area with independent conformal
triangulation and directions with centered differences. Nodal contacts
and ambiguous topology are rejected.

This area is the straight-segment geometry used for conformal previews.
It differs from the cut-volume quadrature in the PDE operator. The
[Serial](../docs/assets/data/cut-area-variation-20261224/serial-ctest.log)
and [CUDA-build](../docs/assets/data/cut-area-variation-20261224/cuda-ctest.log)
focused checks pass.

## Nodal gradients and fixed-integrand volume directions

The grid assembly returns the area gradient in row-major nodal order.
Its contraction agrees with the independent closed-polygon directional
calculation on a domain with a hole.

For a fixed spatial integrand, the cut-polygon integral direction uses
the interface flux of the crossing velocity. Three-point Gauss quadrature
integrates cubic polynomials on each straight segment exactly. Constant
integrands recover the area direction. Linear integrands agree with
centered differences of independently triangulated integrals in the tests.
These directions apply to the polygonal approximation and fixed topology.
The PDE operator uses its own cut quadrature and still needs matching
derivatives for its volume, Nitsche and ghost terms.

[Serial checks](../docs/assets/data/cut-integral-variation-20261224/serial-ctest.log)
and [CUDA-build checks](../docs/assets/data/cut-integral-variation-20261224/cuda-ctest.log)
pass.
