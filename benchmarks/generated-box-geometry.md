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

## Heat conduction

The [heat input](../cases/heat-volume-to-sink-geometry-3d.json) uses the
same box and physical filter. The x-min face has a zero-temperature patch
on normalized intervals [0, 0.5] in y and [0.25, 0.75] in z. Its physical
bounds are y = 2.5 to 3.25 and z = 0.5625 to 0.9375. The face-center rule
selects rows 0–1 and layers 1–2. Other faces are insulated. Inspect the
coordinates and inclusive cell ranges before allocating the FE mesh with

```sh
python3 tools/topd2.py validate cases/heat-volume-to-sink-geometry-3d.json --explain
python3 tests/check_box_geometry.py --physics heat --backend serial \
  --executable build/repo-serial/projection-bin/topd2 \
  --independent --output /tmp/box-heat-serial
python3 tests/check_box_geometry.py --physics heat --backend cuda \
  --executable build/repo-cuda/projection-bin/topd2 \
  --independent --output /tmp/box-heat-cuda
```

| Quantity | Translated or at origin | Doubled lengths |
| --- | ---: | ---: |
| Physical material volume | 1.35 | 10.8 |
| Heat generated throughout the density mesh | 3.375 | 27 |
| Density thermal compliance | 96.94952428 | 3102.38477707 |
| Heat generated inside the solid | 1.79296875 | 14.34375 |
| Maximum solid temperature | 2.03674802 | 8.14699208 |
| Solid thermal compliance | 2.53734268 | 81.19496588 |

At fixed volumetric source and conductivity, temperature scales with
length squared. The heat input scales with volume, so doubling lengths
multiplies compliance by 32. Thresholding at 0.36 retains 68/128 cells
(53.125%). The sharp solve generates heat only in retained cells. Its
smaller heat input must be considered when comparing the two responses.
The density optimization stops after three updates.

The optional checks also compare initial and final objectives, volume
fractions and exported densities before and after translation for six
two-update variants. These cover trilinear sampled sources, prescribed
material and void roles, a mean-temperature objective, two regional
sources, robust projection with phase-field regularization and a
portable matrix-free solve. The material bounds translate with the mesh.
The normalized sources and response regions retain their input values.

The [Serial](../docs/assets/data/heat-box-3d-20261221/serial/report.json)
and [CUDA](../docs/assets/data/heat-box-3d-20261221/cuda/report.json)
exports have identical densities, masks and STL bytes for all three
geometries. Relative differences against Q1 are below 1.17 × 10⁻⁸ for the
density and 2.3 × 10⁻¹⁵ for the solid. The archived
[Serial variants](../docs/assets/data/heat-box-3d-20261221/serial/variants.json)
and [CUDA variants](../docs/assets/data/heat-box-3d-20261221/cuda/variants.json)
agree within 1.1 × 10⁻¹³ in the reported objectives and volume fractions.
