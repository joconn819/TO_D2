# Connected BESO width and stability audit

## Checks fixed before the 192×96 runs

Use the 256×128 baseline and 0.0004 penalty inputs, preserving the
0.075 m density-weighted filter and 0.1875 m window radius (18 cells on
192×96). The 20% load patch intersects right-edge cells 38–57.
Keep the 120-update cap, 0.2% swap budget, cycle detection and best
exact-volume restoration. Enable the existing five-update stability
window. A cycle, a restored best state or the iteration limit alone
cannot establish convergence.

Require both masks to retain floor(0.4 × 192 × 96) cells, one
four-neighbor component, zero checkerboards, both attachments without
repairs, and a consistently oriented watertight positive volume with
relative volume error ≤0.001. Require true optimization residual, solid
free residual and vertical force imbalance ≤1e−8. Check both terminal
and selected objectives. Compare solid compliance, physical perimeter,
boundary loops and the published p90 thickness proxy at equal volume.
Repeat the width estimate with exterior void padding. Report a decrease
as resolved only if it exceeds the two masks' combined one-cell grid
uncertainty under both conventions. Report cost increases separately.
No allowable stiffness or perimeter loss has been specified. Keep the
ranking term experimental while tradeoffs or convergence remain open.

## Which boundary counts as void?

The historical measure uses the exact Euclidean distance from a solid
cell center to the nearest empty cell **inside the mesh**. It takes
eight-neighbor local maxima and reports the 90th percentile of twice
that distance minus one cell. This can count a beam along an outside
edge as almost twice its actual width. A three-cell strip against an
edge, for example, measures five cells. A one-cell void border restores
the three-cell result. Both versions are proxies. Plateaus and junctions
affect the ridge sample population, and a percentile cannot certify
every local thickness.

The [width tests](../tests/test_beso_widths.py) compare distances with
all-pairs enumeration and check known strips and a full rectangle.
The [figure script](plot_beso_width.py) independently recomputes ridge
counts and the 10th, 50th and 90th percentiles with SciPy before drawing
the four new masks. The historical comparison uses exported fields only.

## Matching the applied load

The solver integrates the prescribed traction over the actual face
overlap. The binary update, random seed and the solid profile reader
still selected face centers. On 128×64 that misses rows 25 and 38
(zero-based) for the interval [0.4, 0.6]. Both archived 128×64 masks
lack those cells. Treat those fields as geometry controls only. The
current 128×64 runs protect all 14 rows. The midpoint and overlap rules
coincide on 192×96, where the two optimization runs preceded this fix.
Their saved profiles were reanalyzed with the updated executable.

The [shared row selector](../Geometry/BoundaryPatchRows.hpp) handles
partial faces and excludes endpoint contact. The CLI now rejects masks
that drop part of the prescribed patch and reports the actual vertical
force. The first 128×64 baseline retained all faces but the previous
reader rejected their tags. After correction the full rerun produced
the identical optimization history. All current solid solves integrate
a force of −0.2 to roundoff. The connected volume preflight includes
one cell per interior column for a four-neighbor path between attachments.

## Results

![Full-load baseline and penalized masks, each with both width measurements](../docs/assets/data/beso-width-audit-20261222/comparison.png)

| Mesh and ranking | Selected update | Density compliance at selected / final update | Solid compliance | Perimeter (m) | Loops | Internal / exterior-aware p90 (cells) |
|---|---:|---:|---:|---:|---:|---:|
| 128×64 baseline | 97 | 2.74247 / 2.74860 | 2.74957 | 16.125 | 5 | 15 / 7.25 |
| 128×64 penalty | 119 | 2.78162 / 2.79195 | 2.78886 | 19.844 | 8 | 19 / 9.00 |
| 192×96 baseline | 93 | 2.71816 / 2.71895 | 2.72482 | 16.208 | 5 | 23 / 11.65 |
| 192×96 penalty | 99 | 2.72903 / 2.73482 | 2.73582 | 16.521 | 6 | 21 / 12.42 |

All four solids pass the declared geometry, attachment and equilibrium
gates. They retain 3,276 or 7,372 cells per pair. The maximum true
optimization residual was below 9.99e−9. Both designs on each grid were
still using every available swap at update 120 (16 or 36 pairs).
The penalty raised solid compliance by 1.43% and 0.40%, and perimeter
by 23.1% and 1.93%, respectively. It failed the narrowing test on both
grids. **Keep the width term off by default. Connected BESO still fails
the stability and feature-size checks.** No larger optimization or
local-fraction multiplier adjustment followed this failed screen.

On the two earlier pairs the sign of the measured width change depends
on the boundary convention. The 128×64 fields give 15 → 13 cells
internally and 7.25 → 9.00 with exterior void. The 256×128 pair gives
31 → 23 internally and 15.12 → 19.00 with exterior void. The published
values reproduce exactly under their original convention. They cannot
establish physical narrowing across meshes.

The 128×64 CUDA backend replayed both Serial histories within the
repository tolerances and selected byte-identical profiles. Direct
comparison on both builds also rejects the archived incomplete traction
strip. The CUDA backend uses host FE solves for these cases. All new
Serial and CUDA runs stayed below 300 MiB process RSS.

## Reproduction

Run from the repository root with one thread and a 4 GiB process cap.
The 128×64 Serial and CUDA runs use a 300 s limit per case, the 192×96
Serial runs 900 s. All app builds are serialized.

```sh
ulimit -v 4194304
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 KOKKOS_NUM_THREADS=1 DEAL_II_NUM_THREADS=1
for b in serial cuda; do
  for f in cases/beso-width-control-128x64-clipped-*.json; do
    timeout 300s python3 tools/topd2.py run "$f" --backend "$b" \
      --executable "build/repo-$b/projection-bin/topd2" --output-dir "$b"
  done
done
for f in cases/beso-width-control-192x96-*.json; do
  timeout 900s python3 tools/topd2.py run "$f" --backend serial \
    --executable build/repo-serial/projection-bin/topd2 --output-dir serial
done
python3 benchmarks/check_beso_width.py serial > serial.json
python3 benchmarks/check_beso_width.py cuda --small-only > cuda.json
python3 benchmarks/plot_beso_width.py serial comparison.png
```

The [checker](check_beso_width.py) needs only the Python standard
library. The plot needs NumPy, SciPy and Matplotlib. The [archive](../docs/assets/data/beso-width-audit-20261222/runs.tar.gz)
contains inputs, timing, histories, fields, profiles, validation records
and solid analyses. Rerun the cases to regenerate the full STL files.
[Serial metrics](../docs/assets/data/beso-width-audit-20261222/serial.json) ·
[CUDA metrics](../docs/assets/data/beso-width-audit-20261222/cuda.json)
