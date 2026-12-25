# Spectral volume-constrained search

The opt-in `optimization.spectral_gradient` replaces the OC proposal with
a projected gradient step on the fixed two-field density map. It requires
`oc_line_search` and an unprojected density filter. The first step scales
the largest gradient component to the move limit. Later steps use the
Barzilai–Borwein secant ratio, bounded to a factor of ten per update.
The proposal is projected onto the design box, move bounds and linearized
volume half-space using a scalar multiplier. For the unprojected map the
volume is linear. The existing Armijo search checks the actual objective,
and the existing change and projected-KKT gates control stopping.

The implementation mirrors design, gradient and volume derivative to the
host for the projection. It is intended for the bounded CPU qualification
path and is opt-in. Fixed SIMP or RAMP is supported. Continuation,
regularization, response constraints and projected densities are outside
this mode's current contract.

## Bounded screens

| Grid | Backend | Updates | Objective | Projected stationarity |
| --- | --- | ---: | ---: | ---: |
| Elasticity 80×40 | Serial | 103 | 3.500998 | 0.000300 |
| Elasticity 80×40 | CUDA | 116 | 3.500954 | 0.000773 |
| Heat 80×80 | Serial | 91 | 2.116369 | 0.001859 |
| Heat 80×80 | CUDA | 91 | 2.116369 | 0.001858 |

All four runs meet the 0.01 change and stationarity gates and preserve
volume 0.4. Independent reassembly checks objective, gradients and
monotone accepted histories. The elasticity objective differs by 1.26e-5
relative across backends, but the maximum raw design difference is 0.299
and RMS difference is 0.0141. This is meaningful design-path sensitivity.
Heat's maximum raw difference is 0.000181. The
[archived evidence](../docs/assets/data/spectral-volume-20261224/) includes
histories, raw designs, solve traces and audits.

```sh
python3 tools/topd2.py run cases/elasticity-two-field-simp-spectral-search-80x40.json --backend serial --executable build/repo-serial/projection-bin/topd2 --output-dir /tmp/spectral
build/reference-venv/bin/python benchmarks/check_two_field_oc.py /tmp/spectral --case cases/elasticity-two-field-simp-spectral-search-80x40.json --output /tmp/audit.json
```

## Canonical 2D default grids

The first 512×256 elasticity run reached its 3,600-second limit without
a completed history. The implementation was then changed to reuse the
accepted candidate's state and gradient, removing the duplicate solve.
Both backends passed the independent small-grid checks after this change.

| Grid | Updates | Objective | Last change | Stop |
| --- | ---: | ---: | ---: | --- |
| Elasticity 512×256, state reuse | 750 | 2.933916 | 0.003377 | Iteration limit |
| Heat 512×256, original implementation | 77 | 1.693894 | See history | Change tolerance |

The elasticity run used 44m56s and 254 MiB peak RSS. Its change is below
0.01, but the combined KKT stop did not pass. The heat run used 230s and
206 MiB peak RSS. Both preserve volume 0.4. The large heat run used the
earlier implementation that re-evaluated accepted states. The scale
collector was fixed to recognize line-search solves and KKT-gated stops;
both completed runs were collected from their existing artifacts.
No independent large-field KKT audit is available from optimization-only
output. The full 2.C.3 gate remains open, including the stress stacks and
unpreconditioned CG failure.

[Large elasticity evidence](../docs/assets/data/spectral-volume-20261224/large-elasticity/scale-manifest.json)
· [Large heat evidence](../docs/assets/data/spectral-volume-20261224/large-heat/scale-manifest.json)
· [Timeout record](../docs/assets/data/spectral-volume-20261224/elasticity-timeout.json)

## Density-scaled metric screen

The optional `spectral_density_metric` scales the diagonal metric by
design density divided by the local gradient magnitude, with a relative
floor of 1e−8. The volume projection uses the same metric. This variant
was screened under the existing 120-update budget.

| Grid | Serial | CUDA |
| --- | --- | --- |
| Elasticity 80×40 | Limit at 120, change 0.1 | Tolerance at 74 |
| Heat 80×80 | Limit at 120, change 0.0215 | Limit at 120, change 0.0247 |

Independent reassembly passes, but the variant fails the combined gates
on three of four screens. No canonical large run was launched for it.
[Screen evidence](../docs/assets/data/spectral-density-metric-20261225/).
