# Independent tetrahedral solid reanalysis

TetGen generates a constrained tetrahedral mesh from the validated voxel STL.
Separate SciPy P1 assemblies solve heat conduction and 3D isotropic elasticity.
The adapter preserves the recorded x-face attachment patches and checks their
areas. The elastic load is normalized to the specified vertical resultant.
The input and generated volumes must agree.

## Results

| Case | Tetrahedra | Compliance | Difference from grid solid |
| --- | ---: | ---: | ---: |
| Heat | 3,109 | 0.0121207 | −0.26% |
| Heat | 11,851 | 0.0122462 | +0.77% |
| Heat | 47,772 | 0.0123089 | +1.28% |
| Elasticity | 13,485 | 0.104372 | −3.33% |
| Elasticity | 52,527 | 0.107435 | −0.49% |

The heat residuals are below 1e−10 and heat imbalances below 3e−13.
Elasticity residuals are below 1e−10 and vertical force imbalances below
4e−12. Elastic peak element von Mises stress rises from 1.025 to 1.052.
The two levels do not establish peak-stress convergence.

## Reproduce

Install NumPy, SciPy and TetGen in an isolated Python environment.

```sh
python3 realization/remeshed_volume.py \
  docs/assets/data/heat-volume-to-sink-3d-realization/solid.stl \
  docs/assets/data/heat-volume-to-sink-3d-realization/solid.realization.json \
  build/remeshed-heat-3d --physics heat --max-volume 0.0002 --levels 3 \
  --reference docs/assets/data/heat-volume-to-sink-3d-realization/reanalysis.json
python3 realization/remeshed_volume.py \
  docs/assets/data/elasticity-cantilever-16x16x32-realization/solid.stl \
  docs/assets/data/elasticity-cantilever-16x16x32-realization/realization.json \
  build/remeshed-elasticity-3d --physics elasticity --max-volume 0.0005 --levels 2 \
  --reference docs/assets/data/elasticity-cantilever-16x16x32-realization/reanalysis.json
python3 tests/test_remeshed_volume.py
```

[Meshes, states and reports](../docs/assets/data/remeshed-volume-20261220/)
are archived. The adapter supports one planar attachment per role on any
coordinate axis, including the [bracket's inner load face](l-bracket-3d-case-realization.md),
and uniform heat input. The requested mesh has a 60,000-tetrahedron estimate limit and
the generated mesh a 100,000-tetrahedron limit. General boundary tags and
cavity handling remain open.
