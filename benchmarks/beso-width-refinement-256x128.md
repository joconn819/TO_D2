# Density-weighted connected BESO width screen · 256×128

**Later check.** The [exterior-aware width audit](beso-width-audit.md)
reverses the measured direction of the p90 change on the archived pair.
Use the results here only with their original internal-void convention.
The updated 128×64 tests also retain the full clipped traction interval.

## Question

Does the experimental member-width ranking penalty reduce broad members at a refined grid while keeping the preferred density-weighted sensitivity filter and acceptable equal-volume solid response? This is a single matched CPU Serial comparison; it does not qualify BESO.

## Matched setup

Both runs use the same 256×128 generated cantilever, physical dimensions 2×1 m, centered 20% free-face traction patch, full-height clamp, 40% volume target, `BESO_CONNECTED`, linear material law, 0.075 m density-weighted sensitivity filter, on-the-fly storage, 120-update cap, 0.2 move limit, 0.2% swap budget, and 0.5 realization threshold. The width-penalty case selects a 24-cell window (0.1875 m on this grid) with weight 0.0004; the baseline leaves that optional term off. This maps the prior 12-cell window at 128×64 to the same physical span. Both runs start from the full design and restore the lowest-compliance visited exact-volume state.

The CPU runs were sequential under separate 4 GiB process caps. Peak RSS was 116,924 KiB for baseline and 117,140 KiB with the penalty. The FE operator was assembled Q1 with CG-SSOR. A separate CUDA-backend replay of the width-penalty candidate used 337,760 KiB peak RSS; it exercises the Kokkos design kernels while deal.II finite-element solves remain host-side.

## Results

| Measure | Baseline | Width penalty | Change |
| --- | ---: | ---: | ---: |
| Updates / selected best state | 120 / 108 | 120 / 53 | Both hit the cap |
| Retained cells / volume fraction | 13,107 / 0.399994 | 13,107 / 0.399994 | Matched exactly |
| Solid compliance | 2.791184 | 2.849304 | +2.08% |
| Member-width proxy, median | 15.12 cells | 9.77 cells | −35.4% |
| Member-width proxy, p90 | 31 cells (0.24219 m) | 23 cells (0.17969 m) | −25.8% |
| Perimeter / solid cell | 0.15610 | 0.19852 | +27.2% |
| Boundary loops | 5 | 11 | +6 |
| Four-neighbor components | 1 | 1 | Both connected |
| Solid reanalysis DoFs | 28,254 | 28,798 | — |
| Relative free residual | 2.79e−10 | 2.85e−10 | Both < 1e−8 |
| Vertical force imbalance | 2.92e−12 | 3.71e−12 | Both < 1e−8 |
| Watertight STL | Yes | Yes | Both valid |

![Filtered 256×128 connected BESO baseline and width-penalty fields](../docs/assets/data/beso-width-refinement-256x128/comparison.png)

The width term narrows the median and p90 members at this refinement rung with a modest 2.08% solid-compliance cost. It also increases perimeter by 27.2% and boundary loops from 5 to 11, so the field becomes more intricate. The 0.17969 m p90 proxy remains broad relative to the 1 m beam height. Each case is connected and its whole-cell STL is watertight, volume-consistent, and preserves the clamp and load without adding cells. These facts establish geometric and equilibrium validity, not topology quality.

The CUDA replay passes `tests/check_backend_parity.py` and selects an identical binary mask to CPU; the final design-objective difference is 1.30e−13 and independent solid-compliance difference is 3.87e−13. Both CPU trajectories stop at the 120-update cap with nonzero design changes, and both contain a selected best visited state. One refined grid cannot establish mesh independence or convergence. Keep the density-weighted filter unchanged and continue to label the width penalty experimental and off by default. The next quality step is to test calibrated physical-length control and convergence/solid-response behavior at an additional grid level without changing the filter.

## Reproduction and artifacts

Run the baseline and penalty cases sequentially with the Serial executable and 4 GiB cap:

```sh
python3 tests/run_with_memory_limit.py --memory-mib 4096 -- \
  python3 tools/topd2.py run cases/beso-width-control-256x128-baseline.json \
  --executable build/repo-serial/topd2 --backend serial
python3 tests/run_with_memory_limit.py --memory-mib 4096 -- \
  python3 tools/topd2.py run cases/beso-width-control-256x128-width-penalty-0004.json \
  --executable build/repo-serial/topd2 --backend serial
```

The compact archive contains both case files, CPU histories, density fields, optimizer summaries, realization records, solid reanalysis responses, the CUDA width-penalty replay artifacts, and [paired metrics](../docs/assets/data/beso-width-refinement-256x128/metrics.json). The case inputs can regenerate the STL surfaces. The prior 128×64 parameter screen is in [the width-control report](beso-maximum-width-screen.md).
