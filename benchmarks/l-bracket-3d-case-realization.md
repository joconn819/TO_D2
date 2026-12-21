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
