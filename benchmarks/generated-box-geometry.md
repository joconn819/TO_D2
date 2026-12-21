# Generated boxes in physical coordinates

The [cantilever input](../cases/elasticity-cantilever-geometry-3d.json) uses
8 × 4 × 4 cells on a 3 × 1.5 × 0.75 m box starting at (−1.25, 2.5, 0.375) m.
The clamp stays on the minimum x face. The opposite face carries a vertical
traction of −1 over normalized intervals [0.225, 0.525] × [0.425, 0.825].
Integrating the clipped face patches gives −0.135. Material regions use
physical coordinates and must align with cell faces. The 0.56 m filter
includes 2,240 ordered pairs of cell centers, including self pairs.

Run the following once for each backend with its corresponding executable
and a fresh output directory. The independent checks require NumPy and SciPy.

```sh
python3 tests/check_box_geometry.py --backend serial \
  --executable build/repo-serial/projection-bin/topd2 \
  --independent --output /tmp/box-elasticity-serial
python3 tests/check_box_geometry.py --backend cuda \
  --executable build/repo-cuda/projection-bin/topd2 \
  --independent --output /tmp/box-elasticity-cuda
```

The test solves the translated case, moves it to the origin, then doubles
all lengths and the filter radius at the translated origin. It compares
the initial state and three OC updates. It also checks the VTU bounds,
physical volume, force balance and closed STL volume. With density output
disabled, the translated case must produce the same mask, realization
record and STL byte for byte. CTest runs these checks without the optional
independent solves. The latter assemble separate Q1 systems for the
exported density and the retained cells, checking reactions and moments
to 1e−8 and compliance to a relative tolerance of 2e−6.

## Cantilever results

| Quantity | Translated or at origin | Doubled lengths |
| --- | ---: | ---: |
| Physical material volume | 1.35 | 10.8 |
| Traction resultant | −0.135 | −0.54 |
| Density compliance | 8.23796247 | 65.90369972 |
| Solid compliance | 0.94468962 | 7.55751696 |
| Maximum solid displacement | 7.02732697 | 14.05465394 |

For constant traction and elastic modulus, force scales with area and
displacement scales with length. Their product scales with volume.
The 0.29 threshold retains 111 of 128 cells (86.72%). The density field
averages 40%. This short test checks how geometry passes through the
solver and export paths. The sharp solid exceeds the design budget.

Across all three geometries the Serial and CUDA runs have identical VTU
density values, masks and STL bytes. The largest relative compliance
difference against independent Q1 was 2.17 × 10⁻⁸ or less on the Float32
density export and below 4 × 10⁻¹⁴ on the solid. The largest true relative
residual for a density solve was below 9.8 × 10⁻¹¹. The
[Serial](../docs/assets/data/elasticity-box-3d-20261221/serial/report.json)
and [CUDA](../docs/assets/data/elasticity-box-3d-20261221/cuda/report.json)
reports include all three geometries. Each directory also contains the
translated input, histories, VTU, volume accounting, mask, STL and replay.
