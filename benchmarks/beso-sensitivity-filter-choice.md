# Connected BESO sensitivity-filter choice

## Question

Does the density-weighted one-field sensitivity filter cause the rough connected-BESO cantilever, or does removing it improve the topology? This matched 128×64 CPU Serial comparison changes only the design filter: density-weighted sensitivity filtering with 0.075 m radius versus identity/no filtering. Both cases use the centered 20% right-face load, full left clamp, 40% volume, connected BESO, linear material interpolation, 0.2% equal-volume swap budget, 120 updates, assembled CGSSOR at relative tolerance 1e-8, one CPU thread, and an 8 GiB process memory limit. Both runs reached the update cap.

## Results

| Filter | Solid compliance | p90 member-width proxy | Perimeter / solid cell | Components | Solid residual |
|---|---:|---:|---:|---:|---:|
| Density-weighted, radius 0.075 m | 2.41324 | 15.0 cells | 0.31258 | 1 | 3.1e-10 |
| Identity / none | 2.64171 | 6.2 cells | 0.70147 | 1 | 4.9e-10 |

Both selected 3,276 cells (0.399902 volume fraction), retained the required clamp and centered load patch, and produced watertight realized solids. Peak RSS was 77,828 KiB and 77,152 KiB, respectively. CPU Serial was used for both; no CUDA claim is made for this comparison.

![Matched BESO filter-choice comparison](../docs/assets/data/beso-filter-choice/filter-choice-comparison.png)

## Conclusion

Removing the density-weighted filter does not improve the result. It creates many narrow, irregular branches; the p90 width falls by 59%, but solid compliance rises 9.5% and perimeter per solid cell rises 124%. Keep density-weighted filtering as the reference. The filter choice is not the sole source of poor appearance, and connectivity plus STL validity do not establish topology quality. The width-ranking experiment remains an unqualified heuristic. Next implement a separate, calibrated local-volume maximum-length surrogate with an explicit multiplier update, allow for mandatory attachment cells, and compare its effects against this matched reference before calling any BESO result improved.

Run cases and raw outputs: [density-weighted baseline](../docs/assets/data/beso-filter-choice/baseline/) and [unfiltered case](../docs/assets/data/beso-filter-choice/unfiltered/). Metrics: [JSON summary](../docs/assets/data/beso-filter-choice/metrics.json).
