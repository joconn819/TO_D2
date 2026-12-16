# Cube with a cooled face

The internal unit cube has uniform volumetric source 1, conductivity 1,
zero temperature on the entire x-min face and insulation elsewhere. The
12³ Q1 case starts at density 0.4, with SIMP p=3 and conductivity floor
0.001. The six-update result is a fixed-budget field.

For uniform conductivity k, length L, cross-sectional area A and source q,
the continuum solution is T(x) = q (Lx − x²/2) / k. Its compliance is
q² A L³ / (3k). On a uniform Q1 grid of spacing h along x, the discrete
compliance subtracts q² A L h² / (12k). The initial reference gives
5.124347505692149 versus the analytical Q1 value 5.124347505692212
(relative error 1.23e−14). The continuum value is 5.1332594144.

The integrated Dirichlet reaction is the face heat rate. Both density fields
balance the generated heat 1 to relative error below 1.1e−14; the optimized
field agrees with the native response within 6.24e−9. The solid-only mask
generates 1/3 and its reaction agrees within 1.17e−15. The raw first-cell Q1
gradient gives 0.95833 for the initial face flux; it omits the half-cell
source contribution. Use the integrated reaction for the balance gate.

The response tolerance is 2e−6; free residual and integrated heat-rate
relative errors must be at most 1e−8. The [audit](../docs/assets/data/heat-volume-to-sink-3d-realization/analytic-audit.json)
can be reproduced with:

```sh
python3 benchmarks/check_cooled_cube_reference.py \
  cases/heat-volume-to-sink-3d-realization.json \
  docs/assets/data/heat-volume-to-sink-3d-realization
```

The [independent Q1 report](heat-volume-to-sink-3d-optimized-reference.md)
describes the saved fields and solid artifacts. This case is an internal
analytical reference.
