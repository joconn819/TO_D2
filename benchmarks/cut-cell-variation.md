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
