# Independent triangular heat reanalysis

The planar realization loops are passed to MeshPy's constrained triangular
mesher. A separate P1 finite-element implementation assembles conduction and
uniform heat input with SciPy. The left-side sink attachment cells define the
zero-temperature boundary. This path supports the current left-sink heat
example and does not yet cover arbitrary source tags or elasticity.

## 80×80 realized heat example

The realized area is 0.0584375 m² and the grid-solid compliance is
0.0064968324. Four independently generated meshes preserve the area.

| Triangles | Compliance | Difference from grid solid |
| ---: | ---: | ---: |
| 1,156 | 0.00646717 | −0.46% |
| 4,673 | 0.00654593 | +0.76% |
| 18,649 | 0.00658707 | +1.39% |
| 74,667 | 0.00660768 | +1.71% |

The finest free residual is 5.36e−11 and relative heat imbalance is
4.59e−13. Compliance increases under refinement. The finest result remains
a finite-mesh estimate. The four-level run took 3.84 s and 210,340 KiB peak
host RSS. The [mesh, temperature and report files](../docs/assets/data/remeshed-heat-20261220/)
are archived.

## Reproduce

Install NumPy, SciPy and MeshPy in an isolated Python environment.

```sh
python3 realization/remeshed_heat.py \
  docs/assets/data/heat-center-sink-80x80-realization/profile.json \
  docs/assets/data/heat-center-sink-80x80-realization/realization.json \
  build/remeshed-heat --max-area 0.000078125 --levels 4 \
  --reference docs/assets/data/heat-center-sink-80x80-realization/reanalysis.json
python3 tests/test_remeshed_heat.py
```

The tests check the analytic square solution and a profile with a hole.
The mesh estimate is limited to 250,000 triangles per level.
