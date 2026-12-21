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
