# Stress after 3D L-bracket realization

The [20×20×2 case](../cases/l-bracket-3d-realized-stress.json) runs 20
portable MMA updates with a normalized von Mises KS upper bound of
174.23949 and a volume fraction of 0.4 on the notched domain. Both runs
stop at the update cap. The density results satisfy the bounds. The
thresholded part violates both of them.

| Field | Compliance | Regional KS | Volume fraction |
|---|---:|---:|---:|
| Serial density | 3860.20 | 174.238 | 0.399559 |
| CUDA density | 3852.54 | 174.229 | 0.399556 |
| Either solid | 7908.64 | 1291.554 | 0.597656 |

The backend trajectories differ. At threshold 0.35 both produce byte-identical
masks, STL files and independent CPU solid reports. The 306-cell mask
encloses 0.0765 out of 0.128. The all-cell sampled peak is 1295.01, also
inside the response region. It occurs near (0.361, 0.089, 0.121). Peak
stress is sampled at eight Gauss points per cell. A normalized KS response
cannot guarantee the pointwise maximum. The free residual, net force and
moment errors are below 2.4e-12. These checks establish equilibrium only.

## Case contract

Enable `realization.enabled` and select a threshold in (0,1]. The pilot
uses the same physical support at y=1 and traction patch at y=0.4 as the
optimizer. The extractor restores attached cells, rejects disconnected
anchors, and removes unattached components. It rejects non-manifold surfaces.
In a Serial screen, 0.30 produces a non-manifold contact and 0.40 separates
the attachments. The 0.35 example demonstrates a valid surface with poor
mechanical performance.

The binary mask uses x-fastest order. The voxel record describes that
cleaned mask. The separate solid JSON names the attached cells on the source
grid, including the interior notch face, and records the cleanup counts.
The independent full-material Q1 solve uses the retained mask and the
specified stress measure, signed bound and aggregation over retained
samples in the [same physical region](l-bracket-region-stress.md).
The response and volume feasibility flags are separate. Level 1 of
`solid_refinement_level` doubles the analysis subdivisions on all axes
with the same surface, within the 60×60×6 cap. Level 0 is the default.
The runner accepts `--density-output none` and `--no-realization`.
A two-update check of the first option solved 4,096 refined solid cells
with a free residual of 3.35e-12. The second skipped extraction and reanalysis.

## Reproduction

Use a Python environment with NumPy and SciPy for realization. The two
[archived runs](../docs/assets/data/bracket-realization-3d-20261221/)
used 84,332 and 295,804 KiB peak RSS and took 30.37 and 13.32 seconds
respectively, including the CPU solid solve. CUDA optimizer reductions may
vary between runs.

```sh
ulimit -v 4194304
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 DEAL_II_NUM_THREADS=1 KOKKOS_NUM_THREADS=1
for backend in serial cuda; do
  timeout 180 build/reference-venv/bin/python tools/topd2.py run \
    cases/l-bracket-3d-realized-stress.json --backend "$backend" \
    --executable "build/repo-$backend/projection-bin/topd2" \
    --output-dir "/tmp/bracket-realization-final/$backend"
done
```

## Independent tetrahedral and fixed-grid refinement

The remeshing study holds the 306-cell STL fixed. Each original voxel
is subdivided into 1, 8 or 27 Q1 cells for the grid study. Separately,
TetGen creates three conforming P1 tetrahedral meshes directly from that
STL. Both methods use unit modulus, Poisson ratio 0.25 and the same
downward resultant of −1. The Q1 values use eight Gauss points per cell.
P1 stress is constant within each tetrahedron. The norms use all retained
material, with actual element volumes as weights.

| Discretization | Elements | Compliance | RMS von Mises | Fourth-power mean | Sampled peak |
|---|---:|---:|---:|---:|---:|
| Q1 | 306 | 7908.64 | 312.52 | 499.56 | 1295.01 |
| Q1 | 2,448 | 9336.53 | 341.99 | 573.35 | 1894.09 |
| Q1 | 8,262 | 9830.33 | 351.44 | 596.68 | 2286.29 |
| P1 | 3,744 | 5907.98 | 268.10 | 426.85 | 2133.15 |
| P1 | 11,763 | 7465.97 | 305.87 | 512.09 | 1719.47 |
| P1 | 44,942 | 8691.76 | 331.13 | 561.87 | 2302.31 |

The finest tetrahedral compliance is 9.90% above the original Q1 result
and 11.58% below the refined Q1 result. The two finest meshes happen to
give similar sampled peaks, but the tetrahedral sequence is nonmonotone
and both compliance sequences are still changing. Mesh convergence and
a continuous peak bound remain open.

The remesher selects the exposed positive-y faces of the recorded cells
on the top clamp and the inner notch. Each cell's triangulated face area
is checked independently. All levels preserve 0.08 support area, 0.01
load area and 0.0765 volume. Across all six solves the free residual stays
below 2.41e-10 and force and moment errors below 6e-11. The combined run
used 1,026,908 KiB peak RSS and took 14.51 seconds, overlapping other work.

[Reports, tetrahedral meshes and displacements](../docs/assets/data/bracket-tet-refinement-20261221/)
can be regenerated with NumPy, SciPy and TetGen 0.8.4. The next fourfold
tetrahedral volume reduction would exceed the 60,000-element preflight
estimate. The next uniform Q1 subdivision exceeds the 60×60×6 box cap.

```sh
ulimit -v 4194304
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
timeout 180 python3 benchmarks/l_bracket_tetrahedral.py --output /tmp/bracket-tets
```

## Removing material while preserving the load path

No [uniform threshold](l-bracket-threshold-limits.md) on the archived
3D fields met the 40% volume target with connected attachments. This
separate experiment changes the solid after thresholding. Both policies
start from the same 306-cell prismatic solid at 0.35. Each removes 51
through-thickness columns of two cells each. A removal must preserve all
18 anchor cells, one face-connected component, simple boundary loops and
one through-hole. Candidates are ordered by increasing mean design density
or summed element work uᵀKₑu over a column, breaking ties by x then y.
The work policy solves the full-modulus equilibrium again before each
removal and checks the sum against compliance. It is a greedy stiffness
heuristic with no stress guarantee.

| Order of removal | Cells | Compliance | Regional KS | All-cell peak |
|---|---:|---:|---:|---:|
| Original | 306 | 7908.64 | 1291.55 | 1295.01 |
| Density | 204 | 83390.75 | 4456.17 | 4459.39 |
| Element work | 204 | 8249.76 | 1291.88 | 1295.13 |
| Density, 2× subdivision | 1632 | 112670.69 | 6922.60 | 6926.86 |
| Element work, 2× subdivision | 1632 | 9749.50 | 1889.58 | 1893.87 |
| Density, 3× subdivision | 5508 | 125369.00 | 8652.05 | 8656.92 |
| Element work, 3× subdivision | 5508 | 10268.41 | 2280.94 | 2285.84 |

Both masks meet the volume budget at 0.051 or 39.84375% of the active
domain. Their surface areas fall from 2.225 to 1.990 and 1.870, respectively.
The farthest removed center lies 0.15 and 0.25 from the nearest remaining
center, respectively. This measures discrete change only. The two density
backends give byte-identical masks and STLs for each policy. Cleanup and
all reanalysis use the CPU. The exported solids pass the voxel surface
checks and all equilibrium errors are below 8e-10. Both exceed the 174.24
stress limit on every grid. The original mask and controls are unchanged.

[Summary](../docs/assets/data/bracket-trim-20261221/summary.json) and
[artifacts](../docs/assets/data/bracket-trim-20261221/) include ordered
removals, rejected candidate counts, masks, STLs and fixed-solid refinements.
The combined check took 3.77 seconds and 365,416 KiB peak RSS.

```sh
ulimit -v 4194304
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
timeout 180 build/reference-venv/bin/python benchmarks/l_bracket_trim.py /tmp/bracket-trim
build/reference-venv/bin/python tests/test_l_bracket_realized_3d.py
```
