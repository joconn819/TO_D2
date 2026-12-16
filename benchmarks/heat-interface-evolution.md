# Heat interface evolution pilot

The 49×49 sampled ellipse evolves for three accepted steps at fixed uniform
conductivity and source 4. Every embedded boundary is held at zero temperature.
The Nitsche flux shape functional supplies a descent direction, converted to
nodal speeds by lumped interface basis weights. A scalar correction controls
sampled area, redistancing restores the distance field, and backtracking accepts
only a decrease in recomputed cut compliance with residual and heat balance
below 1e−8. The initial step is half a grid spacing. This is a bounded pilot,
not a converged optimizer or an exact derivative of the discrete operator.

Cut compliance falls from 1.62604 to 1.57487 (3.15%). The largest sampled area
deviation is 0.000516, against a 0.002 gate. The final polygon is independently
reanalyzed with conformal P1 triangles on four refinements. At level 5, 55,969
DoFs give compliance 1.58561 versus cut 1.57487 (0.68% gap); the conformal
initial value is 1.63340. The recovered boundary heat imbalance is still 1.27%,
and decreases under refinement. The fan mesh requires a single contour star
shaped about its vertex mean; seeded holes are outside this conformal slice.

The geometry test also seeds a resolved circular void inside material, rejects
boundary intersections, and checks three area controlled steps with
redistancing. Its maximum sampled area drift is 0.000153. Hole seeding is a
separate geometry check and is not used in the heat optimization.

Build and reproduce under the repository memory limit:

```sh
ulimit -v 4194304
python3 tools/cmake_build.py build/repo-serial --target implicit_heat_interface_evolution --parallel 1
build/repo-serial/verified-bin/implicit_heat_interface_evolution OUT.csv --conformal
ctest --test-dir build/repo-serial -R '^(levelset_evolution2d|implicit_heat_interface_evolution)$' --output-on-failure
```

The [history, conformal results and resource trace](../docs/assets/data/heat-interface-evolution-20261216/)
are archived together. The [elasticity pilot](elasticity-interface-evolution.md)
uses a free cutout boundary. Arbitrary contours and full discrete shape
derivatives remain open.
