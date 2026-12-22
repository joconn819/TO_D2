# Generated half-MBB and centered-sink geometry

The [half-MBB case](../cases/mbb-half-geometry-2d.json) uses a 16 × 6
grid on a 4 × 1.5 rectangle. The horizontal restraint lies on x = −1.25.
The lower left carries the vertical point force −1 at (−1.25, 2.5) and
the upper right carries a vertical roller at (2.75, 4). The optimization
and solid reanalysis both use plane stress. The case resolver now reports
that model and rejects an explicit plane-strain request. The original
zero-origin 3 × 1 input remains the top88 comparison. Different aspect
ratios define separate problems. The full MBB adaptation retains its
canonical bounds and even horizontal subdivision requirement.

The [centered-sink case](../cases/heat-center-sink-geometry-2d.json) uses
an 8 × 8 square with side 2 and the same origin. The sink is on the
minimum x edge over y = 3.25 to 3.75. It selects rows 3 and 4. The square
can move and scale. For arbitrary rectangles use `volume_to_sink`.

Run with NumPy and SciPy. Each test directory must be new. Preflight
checks the physical tags from `validate --explain` before the solve.
Each case uses three OC updates. A second run moves the lower left to
(0, 0) and a third doubles all lengths, including the filter radius,
about the original lower left.

```sh
python3 tools/topd2.py validate cases/mbb-half-geometry-2d.json --explain
python3 tools/topd2.py validate cases/heat-center-sink-geometry-2d.json --explain
python3 tests/check_beam_sink_geometry.py --backend serial \
  --executable build/repo-serial/projection-bin/topd2 --output /tmp/beam-sink-serial
python3 tests/check_beam_sink_geometry.py --backend cuda \
  --executable build/repo-cuda/projection-bin/topd2 --output /tmp/beam-sink-cuda
```

| Quantity | Half-MBB | Centered sink |
| --- | ---: | ---: |
| Ordered filter pairs | 736 | 484 |
| Density volume fraction | 0.50 | 0.40 |
| Retained cells | 71/96 | 40/64 |
| Density compliance | 377.90539 | 46.35427 |
| Solid compliance | 151.90079 | 3.21390 |
| Density compliance after doubling | 377.90539 | 741.66831 |
| Solid compliance after doubling | 151.90079 | 51.42241 |

The fixed point force and unit thickness leave the 2D elastic response
unchanged under uniform scaling. In the heat problem, doubling the edge
length multiplies both the generated heat and temperature by four, giving
16 times the thermal compliance. The heat source acts only on retained
cells during solid replay. Both thresholded designs exceed their volume
targets. These comparisons test scaling and boundary conditions.

The independent Q1 check assembles the exported densities and binary masks
in NumPy. It uses the quadrature-based plane-stress element from the full
beam reference with the half-beam restraints, and the analytical unit
square heat element with three sink nodes. It drops unused nodes and
checks residuals and equilibrium below 1e−8. The comparisons require
relative compliance errors below 2e−6 and unchanged masks.

All six configurations have identical exported density values and STL bytes
on Serial and CUDA. Across both backends, the largest relative compliance
errors against independent Q1 were below 1.1 × 10⁻⁸ on the density export
and 7.7 × 10⁻¹³ on the solid. The canonical 60 × 20 and 120 × 40 half-beam
comparisons with top88 both passed again. See the
[Serial report](../docs/assets/data/beam-sink-geometry-20261222/serial/report.json)
and [CUDA report](../docs/assets/data/beam-sink-geometry-20261222/cuda/report.json).
