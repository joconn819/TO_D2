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
Optimization-only output omits the design. A normal-output heat repeat
and independent audit are recorded below. The full 2.C.3 gate remains
open, including the stress stacks and unpreconditioned CG failure.

[Large elasticity evidence](../docs/assets/data/spectral-volume-20261224/large-elasticity/scale-manifest.json)
· [Large heat evidence](../docs/assets/data/spectral-volume-20261224/large-heat/scale-manifest.json)
· [Timeout record](../docs/assets/data/spectral-volume-20261224/elasticity-timeout.json)

## Canonical heat final-field audit

The normal-output 512×256 heat repeat matches the 77-update stop and
objective 1.693893796. It took 124.38 seconds and 242,776 KiB peak RSS.
Independent sparse Q1 conduction assembly and a direct solve give a
relative objective gap of 4.73e−12, volume 0.4000000000003, and a
recomputed free residual of 7.66e−11. Projected stationarity is
0.0025975 against the 0.01 gate. The centered directional derivative
gap is 3.31e−6. The checker also verifies the accepted history and
recorded solve residuals.

[Final design and audit evidence](../docs/assets/data/canonical-heat-audit-20261225/).
Reproduce with `build/reference-venv/bin/python benchmarks/check_large_spectral_heat.py docs/assets/data/canonical-heat-audit-20261225 --case cases/c3-spectral/c3-spectral-heat-2d-default.json --check-derivative --output /tmp/heat-audit.json`.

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

## Limited-memory quasi-Newton screen

The optional `spectral_quasi_newton` uses five reduced-gradient BFGS
correction pairs, a box and linearized-volume projection, and the existing
Armijo search. Curvature pairs with insufficient positive curvature are
discarded. A non-descent proposal falls back to the spectral step. Fixed
robust projections use the nonlinear volume correction and re-evaluate the
accepted state. Continuations, regularization, response constraints and
multiple loads remain outside this experimental search contract.

| Fixed case | Serial updates / residual | CUDA updates / residual |
| --- | --- | --- |
| Two-field elasticity 80×40 | 60 / 0.00514 | 60 / 0.00514 |
| Two-field heat 80×80 | 75 / 0.00571 | 75 / 0.00571 |
| Robust projected RAMP elasticity 32×16 | 86 / 0.00981 | 86 / 0.00981 |
| Robust projected RAMP heat 16×16 | 120 / 0.01511 | 120 / 0.01842 |

Independent reassembly confirms objective and projected volume on all eight
screens. Projected heat remains iteration-limited. The two-field objectives
are 3.55861 and 2.12795, worse than the earlier spectral screens at
3.50100 and 2.11637. Stationarity does not establish a better optimum.
The [archived screens](../docs/assets/data/quasi-newton-volume-20261225/)
include design and solve histories. The projected audit is reproducible with
`build/reference-venv/bin/python benchmarks/check_projected_quasi_newton.py DIRECTORY --case CASE --output AUDIT`.

The canonical 512×256 elasticity run reached the native combined change
and projected KKT gate at update 541, with objective 2.953931, volume 0.4,
and maximum change 0.000972. It used 2,417.67 seconds and 263,964 KiB
peak RSS under the 3,600-second stop. The objective is higher than the
earlier spectral run at 750 updates (2.933916), which did not pass its
KKT gate.
[Scale evidence](../docs/assets/data/quasi-newton-volume-20261225/large-elasticity/scale-manifest.json).

A normal-output repeat reached the same 541-update stop in 2,479 seconds
at 284,172 KiB peak RSS. Independent sparse Q1 assembly with a geometric
multigrid-preconditioned CG solve gives objective 2.953930968, relative
gap 2.02e−10, volume 0.4000000000004, and recomputed free residual
5.21e−11. The independently fitted projected stationarity is 0.0088643
against the 0.01 gate. A centered directional derivative check gives
relative gap 1.33e−4. The checker also verifies the accepted objective
history and recorded solve residuals. This qualifies the fixed case's
combined stopping test, with no claim of global optimality.

[Final design and audit evidence](../docs/assets/data/canonical-quasi-audit-20261225/).
Reproduce with `build/reference-venv/bin/python benchmarks/check_large_spectral_elasticity.py docs/assets/data/canonical-quasi-audit-20261225 --case cases/c3-spectral/c3-quasi-newton-elasticity-2d-default.json --check-derivative --output /tmp/canonical-audit.json`.
