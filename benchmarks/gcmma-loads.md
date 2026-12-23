# GCMMA with two loads and one shared volume limit

GCMMA took more state solves than MMA in all five comparisons.
At 20 updates its compliance was lower in four. The largest improvement
was for the maximum heat response. The maximum mechanical response
favored MMA. All runs stopped at the update limit. These small examples
test candidate acceptance and load selection, with no convergence claim.

| Objective | Initial | GCMMA | MMA | GCMMA state solves | First GCMMA trials |
|---|---:|---:|---:|---:|---:|
| Mean elastic compliance | 123.1102 | 86.2780 | 87.4820 | 120 | 7 |
| Maximum elastic compliance | 127.2118 | 105.8043 | 98.5719 | 140 | 9 |
| Elastic compliance of B | 119.0086 | 45.3311 | 45.9077 | 94 | 1 |
| Weighted thermal compliance | 29.9939 | 14.4711 | 14.5515 | 118 | 7 |
| Maximum thermal compliance | 40.3567 | 24.1067 | 33.7945 | 126 | 7 |

Each MMA run used 42 state solves, two for the initial design and two
per update. GCMMA also solves both states for each trial, including
the successful trial. The accepted design is evaluated again. For the
maximum objective, a switch between active loads can make the function
nonsmooth. The selected gradient and the retry test are empirical checks
at those switches.

## Scope and independent verification

The [elastic case](../cases/gcmma-elasticity-loads-2d.json) fixes the
left edge under a downward right-edge traction in A. B fixes the bottom
edge under a horizontal top-edge traction of magnitude two.
The [heat case](../cases/gcmma-heat-loads-2d.json) changes the source,
prescribed fluxes and extent of the sink. The weights are 0.4 and 0.6.
A separate one-step control uses a top-level right-edge flux of 0.5.
The previous heat trial path omitted top-level boundary fluxes. Both
physics now reuse the same state evaluation for trials and accepted
designs.

The fixtures use 8×4 Q1 cells, a two-field density filter of radius
0.35, SIMP exponent 3, a 0.1 move limit and 40% volume. Assembled
direct state solves run on the host on both backends. CUDA exercises
the design kernels. GCMMA still requires a single volume inequality,
identity or two-field density mapping, differentiable SIMP or RAMP and
no projection or regularization. Use MMA for the paired stress and
displacement bounds in the [A/B example](native-ab.md).

The [independent checker](check_gcmma_loads.py) reassembles the two
problems from exported physical densities and checks each named response
and aggregate. For the first update it differences all 32 raw variables
with step 1e−5, applies the transpose filter to cell volumes and solves
the primal reciprocal models using SLSQP. It reassembles the true
objective after each trial, starting at curvature 1e−5 and increasing by
a factor of ten until the model is conservative. It compares the trial
count and accepted field with the native output. The native trace records
solve roles and residuals, so the intermediate objective values in the
archive come from the independent replay.

On each backend, 16 runs used 899 state solves. The largest relative
true residual was 8.94e−13 or less. Independent responses differed by
at most 7.82e−8 relative to max(1, |reference|). All six first-step
trial counts matched and the largest absolute density discrepancy was
1.12e−7. All 16 Serial and CUDA histories matched to 5.88e−13 on the
same scale. Trial counts and exported Float32 fields were identical.
Peak process RSS was 68,180 KiB on Serial and 274,060 KiB on CUDA.

## Reproduction

Use a Python interpreter with NumPy and SciPy and the two built app
trees. The checker limits each native run to 180 seconds. Omit
`--run` to audit the extracted directories without running the app.

```sh
ulimit -v 4194304
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 KOKKOS_NUM_THREADS=1 DEAL_II_NUM_THREADS=1
python3 benchmarks/check_gcmma_loads.py serial --run serial
python3 benchmarks/check_gcmma_loads.py cuda --run cuda --compare serial
```

[Run files](../docs/assets/data/gcmma-loads-20261222/runs.tar.gz) ·
[Serial checks](../docs/assets/data/gcmma-loads-20261222/serial.json) ·
[CUDA checks](../docs/assets/data/gcmma-loads-20261222/cuda.json) ·
[Comparison](../docs/assets/data/gcmma-loads-20261222/comparison.json)
