# Connected BESO filter-radius screen

## Question

Does reducing the sensitivity-filter radius thin BESO's broad members without a large loss in realized-solid response?

## Matched setup

The four 128×64 cases use connected BESO, the same 0.2% fixed-volume swap budget, 0.4 target fraction, centered 20% end load, full-height clamp, 120-update cap, and CPU Serial execution. They retain exactly 3,276 cells and realize watertight STL solids for the same plane-strain reanalysis. Only the one-field sensitivity-filter radius changes.

## Results

| Filter radius | Density compliance | Realized solid compliance | p90 width proxy | Perimeter/solid |
|---:|---:|---:|---:|---:|
| 0.075 | 2.41254 | 2.41883 | 15 cells | 0.31258 |
| 0.070 | 2.56875 | 2.58829 | 15 cells | 0.35531 |
| 0.060 | 2.53346 | 2.55971 | 13 cells | 0.39744 |
| 0.050 | 2.55817 | 2.59362 | 7.1 cells | 0.41880 |

All four fields are binary and form one four-neighbor component, with no components of ten or fewer cells. The thinner-member tail at radii 0.060 and 0.050 comes with 5.8% and 7.2% higher realized compliance than the 0.075 result and 27.2% and 34.0% more perimeter per solid cell. Radius 0.070 offers no p90 width reduction and is worse in both response and perimeter than 0.075. These comparisons do not establish mesh-independent feature sizes; the proxy has about one cell of raster uncertainty.

![Matched realized BESO fields at three filter radii](../docs/assets/data/beso-filter-screen-128x64/comparison.png)

## Conclusion

Reducing the filter radius makes some BESO webs thinner, but the resulting fields become more perimeter-heavy and perform worse in equal-volume solid reanalysis. The tested settings do not establish a better overall design than radius 0.075 with the 0.2% swap budget. Keep the quality gate failed; continue with an explicit response/feature tradeoff and mesh-refinement study rather than selecting a radius based on appearance alone.

A separate long-tenure experiment also exposed a stopping interaction: the unchanged-design window could mistake tabu-blocked swaps for convergence. The stop now waits until active tabu entries expire. A 16×8 smoke case with a 20-update tenure and five-update stability window reached its 30-update limit, not a false stability stop. This guard corrects the stop label; it does not improve the BESO topology.

Artifacts: [filter-screen archive](../docs/assets/data/beso-filter-screen-128x64/README.md); cases `cases/beso-quality-128x64-swap-budget-0.2-percent-filter-005-realized.json`, `cases/beso-quality-128x64-swap-budget-0.2-percent-filter-006.json`, and `cases/beso-quality-128x64-swap-budget-0.2-percent-filter-007.json`.
