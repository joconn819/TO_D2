# Burger–Dirker–Meyer heat reference

The [public manuscript](https://repository.up.ac.za/server/api/core/bitstreams/5aa03d09-094f-4f3e-a1bc-940a04c62dc0/content)
defines a cube with a centered square isothermal patch on one face,
insulation elsewhere, conductivity k = kL + θᵖ(kH − kL), and generation
q = qH(1 − θᵖ). The objective is mean temperature under a high-conductivity
volume limit. Section 4 uses a conductivity ratio of 500, volume limit
0.1 and relative patch width 0.1 for its illustrated case.

The independent cell-centered finite-volume reference uses harmonic
face conductivities, unit cube length, kL = qH = 1 and zero sink
temperature. Its adjoint includes the design-dependent source and
conductivity terms. Both projected-gradient and separable moving-asymptote
optimizers ramp p from 1 to 3 over 60 updates. The latter uses a scalar
dual search for its reciprocal volume approximation. The manuscript uses
its own MMA settings and a 50³ mesh. This bounded
reference therefore remains an adaptation. The native application now
supports the design-dependent source for a single 3D NAND MMA mean-temperature
objective with SIMP and no additional loads or response constraints.

| Grid | Projected mean | MMA mean | MMA peak | Gradient check |
|---|---:|---:|---:|---:|
| 10³ | 0.0472234 | 0.0408700 | 0.0713731 | 2.72e−9 |
| 20³ | 0.0509845 | 0.0263455 | 0.0471128 | 9.67e−9 |
| 50³ | — | 0.0169813 | 0.0305378 | 1.18e−7 |

The 10³ and 50³ boundaries use fractional face areas for the centered
patch. The 20³ patch aligns with cell faces. Heat balance errors stay
below 9e−12. The 50³ run took 49.2 s with 159 MiB peak RSS under the
4 GiB process cap. The final designs differ and the temperatures do not establish
mesh convergence or reproduce the published topology.

An independent Q1 comparison on fixed 20³ fields matches total generated
heat and passes equilibrium. The mean temperatures differ substantially.
For the uniform field the FV and Q1 means are 3.87464 and 2.17124, a
78.5% difference relative to Q1. At 40³ they are 3.23688 and 2.41680,
a 33.9% difference. The differences at 60³ and 80³ are 21.6% and
15.8%. For the 20³ MMA field the difference is 47.5%.
The small sink is poorly resolved at these sizes and the two boundary
discretizations differ. These results do not qualify cross-method
agreement. A finer fixed-field study is needed.

Linear fits in 1/n on the 40³, 60³ and 80³ uniform fields extrapolate
to 2.67839 for FV and 2.69197 for Q1. Their difference is 0.50%.
This empirical extrapolation assumes first-order behavior and does not
establish an error bound.

Run `python3 benchmarks/check_burger_dirker_meyer_q1.py` to reproduce
the [comparison](../docs/assets/data/burger-dirker-meyer-20261224/q1-comparison.json).
The full-face manufactured case checks both methods against their
cell-centered and nodal Q1 analytical discrete values.
Add `--extended` to include the 60³ and 80³ uniform fields. The
[extended record](../docs/assets/data/burger-dirker-meyer-20261224/q1-comparison-extended.json)
used 1.75 GiB peak RSS under the 4 GiB cap.

The [run archive](../docs/assets/data/burger-dirker-meyer-20261224/)
contains histories and final densities. With NumPy and SciPy, run
`python3 tests/test_burger_dirker_meyer_heat_fvm.py` for the analytic
full-face and adjoint checks. Reproduce a run with

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 benchmarks/burger_dirker_meyer_heat_fvm.py \
  --grid 20 --output /tmp/grid-20.json
```

Add `--optimizer mma` to reproduce the moving-asymptote runs.

## Native 20³ verification

The [native case](../cases/heat-burger-dirker-meyer-20.json) uses the portable
Q1 operator, a cellwise source and the same conductivity and generation
exponent. Serial and CUDA both reach the 60-update limit at mean temperature
0.01497024, volume fraction 0.1 and gray fraction 0.0515. Independent Q1
assembly agrees with the native final objectives within 1.2e−11 using the
exported densities. Relative heat imbalance is below 5e−13. The maximum
backend density difference is 9.35e−5 and the RMS difference is 2.38e−6.
The objective histories differ by at most 1.45e−12.

The source and conductivity contributions to the adjoint are checked by
directional finite differences in the native heat tests. Run the archived
field checks with `python3 benchmarks/check_burger_dirker_meyer_native.py`.
The [native archive](../docs/assets/data/burger-dirker-meyer-native-20261224/)
contains both runs and the independent results. The finite-volume 20³ MMA
mean is 0.0263455. The different discretizations and optimizer implementations
produce different fields, and neither run establishes mesh convergence or
reproduces the manuscript's 50³ topology.

## Native 40³ refinement

The matched 40³ case preserves the physical sink footprint, filter radius,
volume target and 60-update continuation budget. Both backends stop at
the iteration limit with mean 0.01349648 and gray fraction 0.0243125.
Independent Q1 reanalysis agrees with the CUDA result within 2.91e−12.
The maximum objective-history difference is 3.47e−13 and the RMS density
difference is 4.26e−8. The mean decreases by 9.84% from 20³, and the
mean absolute difference between the restricted fine field and the coarse
field is 0.112. Two levels do not establish convergence.

The Serial and CUDA whole-command times were 862.4 s and 295.2 s,
with peak RSS of 186,516 and 388,240 KiB respectively. These measurements
are from one run per backend. The archive records the commands, resource
logs and build identities. Run
`python3 benchmarks/check_burger_dirker_meyer_refinement.py` to repeat
the independent check and field comparison.
