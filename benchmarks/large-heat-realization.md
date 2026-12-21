# Larger heat realization and independent reanalysis

The 40³ portable heat run supplies 64,000 density cells. At threshold 0.5,
17,840 cells pass the threshold and 148 more preserve the full x-min sink.
The 17,988-cell solid has volume 0.2810625 m³ and 19,152 oriented boundary
triangles. The density run uses a 0.4 volume fraction and stops at 20 updates.
Thresholded and density volumes therefore differ.

The grid-solid heat compliance is 0.0121225060. An independent TetGen/P1
analysis with 42,073 tetrahedra gives 0.0120711748, a 0.4234% difference.
Its relative free residual is 9.61e−11 and heat imbalance is 7.71e−13.
A second mesh with 60,982 tetrahedra gives 0.0120843822, a 0.3145%
gap from grid-solid compliance and a 0.1094% change from the first mesh.
The next requested refinement exceeded the existing 100,000-tetrahedron cap
and was rejected. These two levels do not establish convergence. The density objective is 2.91010 and uses the density-dependent
conductivity and the full design-domain source, which differ from the
solid-only problem.

Under a 4 GiB virtual-memory cap, measured export, grid reanalysis and
tetrahedral reanalysis took 2.00, 0.62 and 3.02 seconds. Their peak RSS
was 178,380, 119,920 and 181,520 KiB respectively. These are individual
process measurements.

## Reproduce

Generate the Serial 40³ 20-update run with
`tools/run_portable_case_scale.py` and its passing pilot. With the optional
TetGen, NumPy and SciPy dependencies installed, run

```sh
python3 tools/export_full_face_heat_voxels.py \
  build/production-portable-scale/3d-serial-20/outputs/heat-volume-to-sink-3d-40cubed.vtu \
  build/large-heat --source-run-id heat-portable-40cubed-20
build/repo-serial/projection-bin/topd2 \
  --solid-heat-voxel-record build/large-heat/record.json \
  --solid-output build/large-heat/grid.json --linear-solver CGJacobi \
  --solver-tolerance 1e-8 --solver-max-iterations 3000 \
  --thermal-conductivity 1 --heat-source 1 \
  --heat-sink-y-min 0 --heat-sink-y-max 1 \
  --heat-sink-z-min 0 --heat-sink-z-max 1
python3 realization/remeshed_volume.py build/large-heat/solid.stl \
  build/large-heat/record.json build/large-heat/remesh --physics heat \
  --max-volume 0.00002 --levels 1 --reference build/large-heat/grid.json
python3 realization/remeshed_volume.py build/large-heat/solid.stl \
  build/large-heat/record.json build/large-heat/remesh-middle --physics heat \
  --max-volume 0.00001 --levels 1 --reference build/large-heat/grid.json
```

The [archive](../docs/assets/data/large-heat-realization-20261220/) contains
the surface, mask, record, independent mesh and state, reports and timing logs.
