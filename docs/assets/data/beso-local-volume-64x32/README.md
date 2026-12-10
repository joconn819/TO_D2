# Connected BESO local-volume controller pilot

This matched 64×32 CPU Serial screen compares an 80-update connected-BESO reference with a local-volume surrogate using 13×13 cell windows, a 0.65 maximum local-fraction target, and two dual steps. Windows that touch the mandatory left clamp or centered right-face load patch are excluded as an explicit attachment transition band. The conservative KS aggregation tolerance is 0.02. All runs use one CPU thread and a per-process 8 GiB virtual-memory cap; peak RSS is about 67 MiB.

The weak dual step reduces the p90 width proxy from 10.7 to 9.0 cells, but increases realized solid compliance by 10.3% and leaves the measured worst eligible local fraction at 0.879, above its 0.65 target. The stronger step reduces that fraction to 0.835, still misses the target, raises solid compliance by 76.7%, and increases p90 width to 11 cells. Neither setting qualifies the topology. Both local-volume cases reach exact target volume, remain connected, and pass the realized-solid residual and force-balance checks.

The weak-step CPU and CUDA runs produce identical binary density and realization records. Their maximum absolute compliance-history difference is 1.20e-12; volume, multiplier, and KS-violation histories are identical. Solid compliance differs by 1.56e-13, and the realized profile records match exactly.

![Baseline and local-volume BESO fields with realized compliance, width, perimeter, and local-fraction metrics](comparison.png)

This is a controller and wiring prototype, not a successful topology result. The current local-fraction surrogate and dual update need calibration and a better feasible move strategy before a larger BESO run. The archive includes case inputs, resolved settings, optimization histories, density fields, realized profiles/STLs, solid reanalysis, and resource records.
