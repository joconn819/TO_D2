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
reference therefore remains an adaptation. The native application does
not yet expose the required design-dependent source for this objective.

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

The [run archive](../docs/assets/data/burger-dirker-meyer-20261224/)
contains histories and final densities. With NumPy and SciPy, run
`python3 tests/test_burger_dirker_meyer_heat_fvm.py` for the analytic
full-face and adjoint checks. Reproduce a run with

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 benchmarks/burger_dirker_meyer_heat_fvm.py \
  --grid 20 --output /tmp/grid-20.json
```

Add `--optimizer mma` to reproduce the moving-asymptote runs.
