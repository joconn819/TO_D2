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

## Finite source and sink transfer

The [patch fixture](fixtures/heat-finite-patches.json) applies a new
thermal problem to the saved 12³ and 40³ solids. Both use unit conductivity,
a zero-temperature sink on x-min over y,z ∈ [0.25,0.75], and unit inward
flux on y-min over x ∈ [0.135,0.235], z ∈ [0.37,0.63]. There is no body
source. The original density optimization and its full-face heat sink
are unchanged. These two solids have different material distributions,
so comparing 12³ against 40³ is not a mesh-convergence test.

The Q1 reference integrates the linear factors over the overlap of each
retained face with the heater. P1 clips boundary triangles to the same
rectangle and integrates the interpolated shape functions. The sink edges
are fitted to both meshes. A missing patch, a partial Dirichlet facet or
shared source and sink nodes fails validation. A cube with full opposing
faces and flux 2 reproduces T=2x at every node within 1e-8.

| Mask | Method | Elements | Compliance | Seconds | Peak RSS (KiB) |
|---|---|---:|---:|---:|---:|
| 12³ | Grid Q1 | 576 | 0.00194771 | 0.006 | 62,088 |
| 12³ | P1 coarse | 3,109 | 0.00168867 | 0.211 | 70,808 |
| 12³ | P1 fine | 11,851 | 0.00192426 | 0.672 | 92,884 |
| 40³ | Grid Q1 | 17,988 | 0.00290719 | 0.104 | 105,780 |
| 40³ | P1 coarse | 42,073 | 0.00275534 | 3.024 | 182,980 |
| 40³ | P1 fine | 60,982 | 0.00278814 | 3.990 | 216,876 |

Each process checks the archived mask digest, volume, source area 0.026,
sink area 0.25, generated heat 0.026 and corresponding sink heat rate.
All relative free residuals are below 1e-10 and relative imbalances below
1.14e-11. The finer P1 compliance is 1.20% and 4.09% below the respective
Q1 values. Further refinement of the 40³ solid remains capped.

Times cover loading and solving plus compressed mesh/state output for P1,
excluding Python startup and final JSON serialization. The saved 40³
[extraction record](../docs/assets/data/large-heat-realization-20261220/export.log)
reports 2.00 seconds and 178,380 KiB. The [patch archive](../docs/assets/data/finite-heat-20261221/)
holds the six reports, four P1 meshes and temperatures. Use one process
per measurement with NumPy, SciPy and TetGen installed.

```sh
ulimit -v 4194304
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for n in 12 40; do
  for method in grid coarse fine; do
    timeout 180 python3 benchmarks/finite_heat_patches.py /tmp/finite-heat \
      --grid "$n" --method "$method"
  done
done
```
