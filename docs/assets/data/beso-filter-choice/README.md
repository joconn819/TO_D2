# Connected BESO sensitivity-filter comparison

Matched 128×64 CPU Serial runs compare the current density-weighted one-field sensitivity filter with identity/no filtering. Both use the centered 20% load, 40% target volume, connected BESO, 0.2% equal-volume swap budget, linear material interpolation, the same 120-update cap, one thread, and an 8 GiB process memory limit. The only changed input is the design filter; the filtered run uses a 0.075 m radius.

The no-filter field is connected and meets volume, attachment, residual, and watertight-solid checks, but it forms a fine irregular web. Its realized solid compliance increases from 2.41324 to 2.64171, its p90 member-width proxy falls from 15.0 to 6.2 cells, and perimeter per solid cell rises from 0.31258 to 0.70147. Thus removing smoothing produces thinner branches at a substantial response and boundary-complexity cost. It does not solve the quality problem or provide a better default.

![Matched density-weighted and unfiltered BESO fields with solid-response and topology metrics](filter-choice-comparison.png)

Each run folder stores its input, resolved settings, optimization history, density VTU, realized profile and STL, independent solid reanalysis, and GNU time resource record. The no-filter option remains available as an experiment; density-weighted filtering stays the reference. BESO remains unqualified. The next useful step is a calibrated local-volume maximum-length surrogate with an explicitly updated multiplier and attachment-aware feasibility checks.
