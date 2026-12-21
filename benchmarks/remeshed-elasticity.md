# Independent triangular L-bracket reanalysis

The realized planar profile is triangulated with MeshPy. A separate SciPy
P1 plane-stress implementation assembles stiffness and applies the original
Gmsh named support and load segments. The load is normalized to the declared
vertical resultant. The adapter checks that the full tagged segment lengths
survive realization.

## 20×20 L-bracket example

The realized area is 0.3575 m² and grid-solid compliance is 155.8605.
Four triangular meshes give the following results.

| Triangles | Compliance | Grid-solid difference | Peak element von Mises |
| ---: | ---: | ---: | ---: |
| 456 | 153.046 | −1.81% | 65.07 |
| 1,834 | 162.881 | +4.50% | 97.05 |
| 7,110 | 167.761 | +7.64% | 138.85 |
| 28,492 | 170.138 | +9.16% | 201.41 |

The finest relative free residual is 2.01e−11 and vertical force imbalance
is 7.67e−12. The peak stress increases substantially with refinement near
sharp corners. These results do not qualify a converged peak stress or
establish compliance with the density-field stress limit. The run took
2.72 s and 273,908 KiB peak host RSS.

## Reproduce

Install NumPy, SciPy and MeshPy in an isolated Python environment.

```sh
python3 realization/remeshed_elasticity.py \
  docs/assets/data/l-bracket-realized-stress-20261216/profile.json \
  docs/assets/data/l-bracket-realized-stress-20261216/realization.json \
  cases/meshes/l-bracket-20x20.msh build/remeshed-elasticity \
  --max-area 0.00125 --levels 4 \
  --reference docs/assets/data/l-bracket-realized-stress-20261216/solid-reanalysis.json
python3 tests/test_remeshed_elasticity.py
```

[Mesh, displacement and result files](../docs/assets/data/remeshed-elasticity-20261220/)
are archived. The implementation supports one named support group and one
vertical resultant load group in plane stress. General 3D remeshing and
other boundary conditions remain open.

## Fixed in-budget stress bracket, four refinement levels

The [40×40 normalized design](../docs/assets/data/l-bracket-native-stress-normalized-20261216/40x40/optimization.json)
stopped after 100 updates with compliance 419.09, active volume fraction
0.399952 and regional von Mises KS 32.71820 against a 32.71891 bound.
Its [largest valid in-budget mask](l-bracket-threshold-limits.md) retains
395 cells, including both attachments, for an area of 0.246875 and active
fraction 0.385742. The equivalent sharp solid is much more compliant and
exceeds the stress bound on every mesh.

![Fixed bracket profile and two sequences of regional stress](../docs/assets/data/bracket-planar-20261221/refinement.png)

| Q1 cells | P1 triangles | Q1 compliance | P1 compliance | Q1 regional KS | P1 regional KS |
|---:|---:|---:|---:|---:|---:|
| 395 | 1,272 | 8,604.84 | 7,513.05 | 1,093.17 | 1,229.18 |
| 1,580 | 4,896 | 10,052.70 | 9,553.40 | 1,557.08 | 1,666.04 |
| 6,320 | 19,661 | 10,779.25 | 10,582.23 | 2,098.15 | 2,218.15 |
| 25,280 | 78,770 | 11,108.09 | 11,017.52 | 2,800.86 | 2,875.82 |

Each row halves the preceding Q1 spacing and quarters the maximum
triangle area. Both sequences keep the same stair-stepped boundary.
The P1 compliance difference relative to Q1 shrinks from 12.69% to
0.82%. The last changes within the sequences are still 3.05% and
4.11%, respectively. The stress values continue to increase substantially.
The full-modulus sharp-solid solve gives no evidence of a converged
peak or of stress feasibility after thresholding.

Both analyses use plane stress, E=1 and ν=0.25. The top edge is fixed and
a uniform traction applies a vertical resultant of −1 on the named
0.05-wide notch segment. The P1 load moment about the origin is −0.975.
Both solvers pass force and free-residual checks below 4e-9. Each P1 mesh
also passes the moment check. Both use the normalized exponential average
with parameter 2 on y below 0.9, excluding radii of 0.1 around the inner
corner and load center. Q1 uses four equal-weight Gauss samples per cell,
P1 the triangle area and centroid. Their finest sampled areas are
0.198655 and 0.198645. This is a quadrature approximation of the region.

The [archive](../docs/assets/data/bracket-planar-20261221/) includes the
profile, P1 meshes and displacements, report and resource measurements.
The four-level check took 8.29 seconds and 657,004 KiB peak RSS. Reproduce
with NumPy, SciPy and MeshPy, plus Matplotlib for the optional plot.

```sh
ulimit -v 4194304
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
timeout 180 python3 benchmarks/l_bracket_planar_refinement.py /tmp/bracket-planar
python3 benchmarks/plot_planar_bracket.py /tmp/bracket-planar
```
