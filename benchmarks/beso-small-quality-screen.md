# BESO small-grid topology-quality screen

This screen tests the roadmap response to the rough BESO fields at 64×32 and 128×64 before another large run. Each cantilever is a 2×1 rectangle fixed on the left, with a downward traction over the centered 20% of the right face and a 40% volume target. The base density sensitivity-filter radius is 4.8 cell widths (0.15 at 64×32 and 0.075 at 128×64); a separate connected-BESO probe doubles it to 9.6 cell widths. All runs used CPU Serial, assembled CGSSOR, one thread, requested relative tolerance 1e-8, maximum 5,000 solver iterations, and a 120-update budget. The 128×64 cases used on-the-fly filter storage. Every individual process ran sequentially under an 8 GiB virtual-address-space limit.

The methods do not have identical material laws or starting designs. BESO starts fully solid, enforces binary density, and is restricted to linear SIMP p=1. OC and MMA start at target volume and use SIMP p=3. Therefore raw compliance values across these groups are not an optimizer ranking. OC/MMA gray fraction and their thresholded topology metrics are shown separately.

## Results

Topology metrics use a 0.5 density threshold, four-neighbor cell connectivity, and the count of cells in components of at most ten cells. `Perimeter/solid` is the number of exposed four-neighbor cell edges divided by occupied cells; lower values indicate a less jagged/coarser boundary but do not by themselves mean a better design. All reported maximum true residuals are below 1e-8.

### 64×32

| Method | Compliance | Volume | Gray fraction | Components | Cells in ≤10-cell islands | Perimeter/solid | Last design change | Stop |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| Classic BESO, p=1 | 3.42787 | 0.399902 | 0 | 13 | 13 | 0.630 | 0.01953 | 120-update cap |
| Connected BESO, p=1 | 3.32440 | 0.399902 | 0 | 1 | 0 | 0.586 | 0.01855 | 120-update cap |
| Connected BESO, 2× filter | 4.08601 | 0.399902 | 0 | 1 | 0 | 0.503 | 0.00879 | 120-update cap |
| OC, SIMP p=3 | 4.58246 | 0.400000 | 0.693 | 1 at threshold | 0 | 0.494 | 0.00495 | Change tolerance |
| MMA, SIMP p=3 | 4.58123 | 0.400000 | 0.693 | 1 at threshold | 0 | 0.508 | 0.00492 | Change tolerance |

### 128×64

| Method | Compliance | Volume | Gray fraction | Components | Cells in ≤10-cell islands | Perimeter/solid | Last design change | Stop |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| Classic BESO, p=1 | 2.64781 | 0.399902 | 0 | 14 | 20 | 0.404 | 0.01978 | 120-update cap |
| Connected BESO, p=1 | 2.53385 | 0.399902 | 0 | 1 | 0 | 0.394 | 0.01367 | 120-update cap |
| Connected BESO, 2× filter | 3.03054 | 0.399902 | 0 | 1 | 0 | 0.327 | 0.01245 | 120-update cap |
| OC, SIMP p=3 | 2.86078 | 0.400000 | 0.335 | 1 at threshold | 0 | 0.281 | 0.00565 | 120-update cap; near tolerance |
| MMA, SIMP p=3 | 2.86200 | 0.400000 | 0.333 | 1 at threshold | 0 | 0.282 | 0.00449 | Change tolerance |

The connected 128×64 base-radius screen has one component and no tiny islands; its binary volume is within one cell of the requested target. The 2× radius lowers perimeter/solid from 0.394 to 0.327, while increasing compliance by 19.6%. The base-radius connected run is not converged: its final design change is 0.01367 and it stops at the cap. Classic BESO also remains move-bound. The OC run ends at the cap just above its 0.005 change tolerance, while MMA reaches the tolerance at update 55.

The connected update also had a ranking inconsistency: it formed its desired set using temporally smoothed BESO scores, then ranked connected edits using raw scores. It now returns and uses the same smoothed scores for its connectivity-constrained edits. A CPU Serial regression test reverses raw candidate order while preserving the smoothed preference and verifies the selected swap, volume, and connectivity. The 64×32 and 128×64 connected results above use the corrected ranking. The base-radius 128×64 connected run took 32.51 seconds wall time and 70,464 KiB peak RSS; its repeated optimization history matched byte for byte. At the time, the CUDA regression rebuild was blocked because `nvcc` was not discoverable in the build environment. CUDA 13.3 is now installed persistently at `~/.local/cuda-13.3`, and `tools/cmake_build.py` supplies that toolkit path even in clean shells. The CUDA regression itself remains unverified.

![Five-method 64×32 BESO quality comparison](../docs/assets/data/beso-small-quality-screen/64x32/comparison.svg)

![Five-method 128×64 BESO quality comparison](../docs/assets/data/beso-small-quality-screen/128x64/comparison.svg)

## Interpretation and next step

Connected BESO improves the connectivity and small-island metrics, and the corrected ranking lowers its 128×64 compliance relative to the matched classic BESO p=1 run. The fields are still fixed-budget evidence, not converged designs. The wider filter produces thicker, less jagged members at a sizeable compliance cost. OC/MMA p=3 controls remain partly gray, so their thresholded contour and raw compliance cannot be treated as a direct binary comparison.

Keep BESO quality qualification open. Next add a decreasing evolutionary-rate or move-budget schedule and a stopping rule for fixed-volume swaps; compare the resulting binary design with independently threshold-realized OC/MMA fields at the same grid and response. Freeze explicit requirements for convergence, attachments, connectivity, volume, island count, member width, and solid reanalysis before scaling BESO back to 512×256.

## Reproduction

Each case file is in [`cases/`](../cases/), and each archive folder includes the case, resolved settings, history CSV, linear-solve true-residual trace, timing, summary, and density VTU. For example:

```sh
python3 tools/topd2.py run cases/beso-quality-128x64-beso-connected.json \
  --executable build/repo-serial/topd2 --no-realization
```

The archived 128×64 connected run’s GNU time record, topology metrics, and rendered comparison are under [`docs/assets/data/beso-small-quality-screen/`](../docs/assets/data/beso-small-quality-screen/). To regenerate both vector comparison panels and independent topology metrics:

```sh
python3 tools/render_beso_quality_screen.py \
  --root docs/assets/data/beso-small-quality-screen/64x32 --nx 64 --ny 32
python3 tools/render_beso_quality_screen.py \
  --root docs/assets/data/beso-small-quality-screen/128x64 --nx 128 --ny 64
```
