# Discrete polygon area variation

`Geometry/PolygonAreaDerivative2D.hpp` differentiates the oriented area
of the straight-segment contour used by the cut-cell geometry. It takes a
direction in nodal level-set values. Each edge crossing is differentiated
through its linear interpolation parameter, then the signed polygon area
sum is differentiated. Outer and hole contours carry opposite orientation.

The derivative is local to fixed crossing topology. The utility requires
nonzero nodes, closed manifold interfaces strictly inside the box and
resolved cut geometry. It does not differentiate midpoint-sampled area or
the PDE discretization. It is separate from the continuum normal-speed
area integral used by the evolution pilot.

A 49×49 annular test compares the directional derivative with a centered
difference at step 1e−6. Both builds report absolute error 1.88e−10. A
positive rescaling direction also gives zero area variation.

The [test logs](../docs/assets/data/polygon-area-20261224/) record the
checks. Reproduce with

```sh
ulimit -v 4194304
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 DEAL_II_NUM_THREADS=1
cmake -S . -B BUILD
python3 tools/cmake_build.py BUILD --target test_polygon_area_derivative2d --parallel 1
ctest --test-dir BUILD -R '^polygon_area_derivative2d$' -V
```
