# L-shaped benchmark source crosswalk

Rutsch, Fina and Freitag, [Structural topology optimization with simultaneous
stress and displacement constraints considering multiple load cases](https://doi.org/10.1007/s00158-024-03954-0),
Section 4.1, Figure 3 and Tables 1–3 define the reference considered here.
The [author-hosted paper](https://publikationen.bibliothek.kit.edu/1000180149/157899948)
was checked for the geometry and numerical settings. This is a source
specification, with no new reproduction claim.

| Setting | Published L-shaped example | Current implementation gap |
|---|---|---|
| Domain | 1 m square envelope, 0.4 m wide left and bottom legs | Existing [L-bracket adaptation](l-bracket-optimized-peaks.md) has a true notch. Its support and load setup must be matched to the source figure before comparison. |
| Boundary data | Top of left leg clamped. Downward 1 N force spread over 0.05 m near the outer end of the inner horizontal edge. | Confirm clipped traction integration and support tags on the inner boundary. A right-end cantilever patch does not reproduce this load. |
| Material and mesh | Plane stress, thickness 1 m, E = 100,000 N/m², ν = 0.3, 200×200 square grid with 25,600 active elements | Existing bracket pilots use different material and mesh settings. |
| Stress | Element-center base-material von Mises stress with density relaxation ε = 0.2. Stress limits exclude padding. | Current cantilever constraints sample KS stress over a region. Match the relaxation, sampling and padding exclusion before comparing utilization. |
| Density mapping | SIMP exponent 3, minimum physical density 1e−9, filter radius 0.015 m, padding of filter-radius width, projection β from 0.1 to 5 | Current bracket and scoped-load examples use different filters, floors and projection schedules. |
| Optimization | Minimize volume with local stress and displacement constraints using augmented Lagrangian and steepest descent. Displacement limits can cover sets of nodes. | The [scoped cantilever](scoped-compression-transverse.md) minimizes compliance with MMA, a regional KS bound and a point displacement constraint. |
| Comparison | Section 4.1 tests stress limit 70 N/m² with vertical displacement limits 0.01 and 0.003 m, and 500 N/m² with 0.003 m. The stress-only comparison reports volume 0.206 and stress utilization 1.005. | No matched numerical result has been produced. The 0.206 value is for the stress-only run. |

The paper's L-shaped example uses a single applied load. Its multiple-load
formulation and the separate compression/transverse examples are distinct
tests. The next source-matching work is to verify boundary integration,
implement the source stress relaxation and nodal constraints, then compare
volume and utilization under the stated projection and padding rules.
Qualification remains subject to the Stage 2 gates.

## Fixed-field setup check

A 20×20 coarse geometry check now uses the source's 40% legs, top clamp,
0.05 m inner-edge segment, −1 N resultant, plane-stress E=100,000 and
ν=0.3. The independent Q1 assembly and native Gmsh reference give
compliance 0.00108827224560 with relative difference 3.06e−12. The native
reference accepts traction intensity, so the check supplies −20 N/m over
the 0.05 m segment. Both free residual and vertical force balance pass.

The same check now covers the following fixed-solid grids.

| Grid | Compliance | Relative native difference |
| --- | ---: | ---: |
| [40×40](../docs/assets/data/rutsch-source-setup-20261224/rutsch-setup-40.json) | 0.00110610837335 | 1.40e−11 |
| [80×80](../docs/assets/data/rutsch-source-setup-20261224/rutsch-setup-80.json) | 0.00111312724753 | 5.38e−11 |
| [160×160](../docs/assets/data/rutsch-source-setup-20261224/rutsch-setup-160.json) | 0.00111604242584 | 2.24e−10 |

All grids preserve the 0.05 m segment and −1 N resultant. The finest
independent solve used 206,372 KiB peak RSS under the 4 GiB cap.

This verifies the stated geometric and elastic setup for a uniform solid
field. It does not implement the source's local stress relaxation, nodal
displacement constraints, padding, volume objective or augmented Lagrangian.
The source optimization comparison remains open.

[Setup audit](../docs/assets/data/rutsch-source-setup-20261224/rutsch-source-check.json)

```sh
ulimit -v 4194304
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 build/reference-venv/bin/python \
  benchmarks/rutsch_l_bracket_setup.py \
  --executable build/repo-serial/projection-bin/topd2 --output /tmp/rutsch-setup.json
```

Use `--grid 40`, `--grid 80` or `--grid 160` for the finer checks.

## Independent relaxed center-stress reference

The [independent stress reference](rutsch_relaxed_stress_reference.py)
implements the source's element-center base-material von Mises stress
multiplied by `rho / (0.2 + 0.8 rho)`, following equations 9–12 of
[Rutsch et al.](https://doi.org/10.1007/s00158-024-03954-0).
The state uses SIMP stiffness proportional to `rho³`. A weighted sum of
local stresses exercises the transpose Jacobian through one adjoint solve,
including the explicit relaxation derivative and the state derivative.
Deterministic nonuniform physical densities are checked by central differences.

The 20², 40², 80² and 160² checks have directional relative errors below
2.8e−6 and state residuals below 2e−11. This reference tests the stress
functional and its derivative. It does not yet provide native local constraints
or the source's augmented-Lagrangian optimizer.

[20](../docs/assets/data/rutsch-relaxed-stress-20261224/grid-20.json)
· [40](../docs/assets/data/rutsch-relaxed-stress-20261224/grid-40.json)
· [80](../docs/assets/data/rutsch-relaxed-stress-20261224/grid-80.json)
· [160](../docs/assets/data/rutsch-relaxed-stress-20261224/grid-160.json)

```sh
ulimit -v 4194304
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 build/reference-venv/bin/python \
  benchmarks/rutsch_relaxed_stress_reference.py --grid 40 --output /tmp/stress.json
```

## Separate-state augmented Lagrangian check

The [two-state reference](rutsch_scoped_al_reference.py) exercises a
volume objective, element-center relaxed stress constraints on a vertical
load, and nodal horizontal displacement constraints on a separate horizontal
load. Each state has its own adjoint. The shared stiffness factorization is
reused for the separate right-hand sides. The load vectors are never added.
The test uses nonzero local multiplier estimates and separately normalized
stress and displacement penalties, following the form of equation 24.

Directional checks on 20²–160² grids agree within 4.2e−7 relative. Both
constraint families are violated at the test field, so their derivative
contributions are exercised. This is a derivative check with an illustrative
second load and selected nodes. It does not reproduce the paper's
optimization trajectory or certify constraint feasibility.

[20](../docs/assets/data/rutsch-scoped-al-20261224/rutsch-al-20.json)
· [40](../docs/assets/data/rutsch-scoped-al-20261224/rutsch-al-40.json)
· [80](../docs/assets/data/rutsch-scoped-al-20261224/rutsch-al-80.json)
· [160](../docs/assets/data/rutsch-scoped-al-20261224/rutsch-al-160.json)

```sh
ulimit -v 4194304
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 build/reference-venv/bin/python \
  benchmarks/rutsch_scoped_al_reference.py --grid 40 --output /tmp/scoped-al.json
```

The same derivative check now covers an extruded 3D bracket at
[20×20×2](../docs/assets/data/rutsch-scoped-al-20261224/rutsch-al-20x2.json)
and [40×40×4](../docs/assets/data/rutsch-scoped-al-20261224/rutsch-al-40x4.json).
The directional errors are below 1.3e−7 and the state residuals below 4e−12.
These are illustrative 3D extensions of the local constraint formulation.

```sh
ulimit -v 4194304
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 build/reference-venv/bin/python \
  benchmarks/rutsch_scoped_al_reference.py --grid 40 --depth 4 --output /tmp/scoped-al-3d.json
```

## Bounded volume optimization pilot

The [independent volume pilot](rutsch_volume_al_pilot.py) now exercises
local relaxed center-stress constraints and downward nodal displacement
constraints on the source L-shaped load. It uses a projected density field,
SIMP, and separate local multiplier arrays. The source's single applied
load supplies both constraint families in this particular example.
Stress constraints exclude centers within 0.015 m of the boundary.

A 200-update adaptive steepest-descent pilot with a 1e−6 stiffness floor
gives the following independently reassembled results.

| Grid | Volume | Stress utilization | Displacement utilization |
| --- | ---: | ---: | ---: |
| [20²](../docs/assets/data/rutsch-volume-pilot-20261224/sdm-floor-audit-20.json) | 0.30543 | 0.99208 | 1.00097 |
| [40²](../docs/assets/data/rutsch-volume-pilot-20261224/sdm-floor-audit-40.json) | 0.24945 | 1.21982 | 1.62246 |

The 20² field meets the pilot constraints to a 0.001 utilization tolerance. The 40² field
fails both limits and cannot support a source-volume comparison. The
continuation is compressed to the pilot budget, the filter lacks exterior
padding, and the stiffness floor changes the source interpolation. The
source's 0.206 stress-only volume is a different problem. Source
qualification and native local constraints remain open.

The pilot also offers a bounded L-BFGS-B variant. Its
[20²](../docs/assets/data/rutsch-volume-pilot-20261224/grid-20.json)
and [40²](../docs/assets/data/rutsch-volume-pilot-20261224/grid-40.json)
fields were reassembled with the [audit script](check_rutsch_volume_pilot.py).
The 40² variant also fails the constraints. These experiments end at their
declared budgets.

```sh
ulimit -v 4194304
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 build/reference-venv/bin/python \
  benchmarks/rutsch_volume_al_pilot.py --grid 20 --method sdm \
  --stiffness-floor 1e-6 --output /tmp/pilot.json
build/reference-venv/bin/python benchmarks/check_rutsch_volume_pilot.py /tmp/pilot.json
```

### Refinement and conservative comparison

A separate 40² run initialized from the 20² design and held projection
sharpness at five. The [warm-started audit](../docs/assets/data/rutsch-volume-pilot-20261224/sdm-warm-audit40.json)
still finds stress utilization 1.2758 and displacement utilization 1.9132
after 200 updates.

A [conservative KS comparison](rutsch_feasible_volume_reference.py) uses
two aggregated inequalities and SLSQP with a 60-iteration, 200-state
budget. It retains the lowest-volume evaluated feasible point if the
optimizer stops early. The [20²](../docs/assets/data/rutsch-volume-pilot-20261224/ks-audit-20.json)
and [40²](../docs/assets/data/rutsch-volume-pilot-20261224/ks-audit-40.json)
fields satisfy the sampled limits. Their volumes are 0.8843 and 0.6623.
The 20² run exhausts the state budget and the 40² run reaches its
iteration cap. These feasible fields provide a comparison for future
restoration methods. Neither run establishes an optimum.

A move-limited KS variant bounds each SLSQP subproblem to 0.05 design
change, with 20 stages of five iterations. The
[20²](../docs/assets/data/rutsch-volume-pilot-20261224/move-audit-20.json)
and [40²](../docs/assets/data/rutsch-volume-pilot-20261224/move-audit-40.json)
fields are feasible with volumes 0.8843 and 0.8841. The bounded variant
does not improve the 40² volume over the unrestricted comparison.

Starting local AL from the feasible 40² KS field with fixed projection and
a higher initial penalty also loses feasibility. The
[200-update audit](../docs/assets/data/rutsch-volume-pilot-20261224/al-ks-seed-audit40.json)
reports stress and displacement utilizations of 1.6594 and 1.9441.
The next source-pilot work requires a feasibility-preserving local update
or a better calibrated multiplier schedule.

## Separate stress and displacement load pilot

The [two-state volume pilot](rutsch_separate_volume_reference.py) applies
vertical traction to the stress state and horizontal traction of equal
resultant to the displacement state. It constrains both signs of horizontal
nodal displacement. Each state has its own adjoint. Conservative KS
constraints use parameter 40. These load directions and displacement
limits are illustrative extensions of the source problem.

| Run | Volume | Stress utilization | Displacement utilization | Stop |
| --- | ---: | ---: | ---: | --- |
| 20², limit 0.003 | 0.88433 | 0.73871 | 0.15061 | 200 evaluations |
| 40², limit 0.003 | 0.70655 | 0.97750 | 0.24802 | 60 iterations |
| 40², limit 0.00075 | 0.88415 | 0.64984 | 0.61149 | 200 evaluations |
| 40², warm start, limit 0.00085 | 0.68770 | 0.98639 | 0.91525 | 60 iterations |

The warm run starts from the 40² loose-limit field, which is feasible
under the tighter 0.00085 limit. Its displacement KS residual is
−9.58e−6 and stress KS residual is −0.00931. Independent reassembly
matches metrics within 2.1e−13 across all four runs. State residuals are
below 2.7e−12. Directional gradient errors are below 2e−8.
All runs reach a budget limit. No optimum or mesh-convergence claim follows.
The filter still lacks the source padding and the stiffness floor remains.

[Pilot fields and audits](../docs/assets/data/rutsch-separate-volume-20261225/)

```sh
ulimit -v 4194304
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
PY=build/reference-venv/bin/python
$PY benchmarks/rutsch_separate_volume_reference.py --grid 40 --output /tmp/seed.json
$PY benchmarks/rutsch_separate_volume_reference.py --grid 40 \
  --displacement-limit .00085 --seed /tmp/seed.json --output /tmp/warm.json
$PY benchmarks/check_rutsch_separate_volume.py /tmp/warm.json --output /tmp/audit.json
```

### Padding sensitivity

The [padding screen](rutsch_padding_screen.py) compares active-cell
normalization with a zero-exterior filter normalized over the full
cell-center lattice stencil. This defines one explicit padding convention
for sensitivity testing. The source's precise padding implementation has
not been established. The screen uses fixed nonuniform designs and two
independent load states, without optimizing them.

At 20² and 40² the radius contains no neighboring cell centers, so the
filters coincide. At 80² and 160² the minimum padded row sums are 0.8
and 0.49235. At 160² the stress utilization changes from 1.21034 to
1.36642 and the horizontal displacement utilization from 0.19184 to
0.36543. The full objective and constraint directional derivative checks
pass within 4.7e−7 across all grids. Filter transpose checks also pass.
These measurements show why padding needs qualification before comparing
optimized volumes to the source.

[Screen evidence](../docs/assets/data/rutsch-padding-20261225/)

```sh
ulimit -v 4194304
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
build/reference-venv/bin/python benchmarks/rutsch_padding_screen.py \
  --grid 160 --output /tmp/padding-160.json
```

### Extruded 3D separate-load pilot

The same bounded reference now supports a 20×20×2 extruded bracket.
The 0.2 m thickness and the unit resultant change the stress scale.
With the 2D stress limit of 70, the full-solid field already has
utilization 2.415. The 200-evaluation run returns an infeasible field
with stress utilization 691 and displacement utilization 18,375.
It provides no feasible volume result.

An illustrative 350 stress limit scales the bound by the inverse
thickness. The separate 3D run reaches volume 0.69506, stress utilization
0.85162 and horizontal displacement utilization 0.98424. Both KS
inequalities are feasible, and independent reassembly differs by less
than 4.5e−14. The run reaches its 60-iteration cap. The 3D geometry
and bound scaling are extensions of the 2D source problem.

A warm run tightens the illustrative stress limit to 300, using the
350-limit field as its feasible seed. At the 60-iteration cap the volume
is 0.66923, stress utilization 0.999689 and displacement utilization
0.979160. Both KS constraints are active within 1.1e−6 of zero.
Independent reassembly agrees within 1.0e−13. This remains a bounded
discrete result without an optimality or mesh-convergence certificate.
The [projected KKT estimate](../docs/assets/data/rutsch-separate-volume-20261225/kkt-3d-warm.json)
has stationarity residual 0.594 and complementarity 1.68e−5.
The objective gradient is scaled by its largest absolute component before
fitting nonnegative multipliers. Directional differences agree within
2.9e−8. The stationarity result is poor despite the feasible constraints.
Scaling the SLSQP objective by 200 and restarting from that field
returned the same best feasible design after 59 iterations and 138
evaluations. The stationarity estimate did not improve.

Two further bounded experiments start from the warm 300-limit field.
The [restoration experiment](rutsch_restored_volume.py) reserves evaluations
for interpolation toward a verified feasible solid anchor. It exhausted
its optimization budget after 29 iterations and retained the seed.
The [projected direction experiment](rutsch_feasible_direction.py) solves
a two-multiplier linearized subproblem and backtracks against both nonlinear
constraints. It accepted 44 steps within 200 evaluations and reduced volume
to 0.63398. Independent reassembly confirms feasibility, but the projected
stationarity estimate is 0.6765 and complementarity is 0.0252. It has not
established an optimum.

[3D fields and audits](../docs/assets/data/rutsch-separate-volume-20261225/)

```sh
build/reference-venv/bin/python benchmarks/rutsch_separate_volume_reference.py \
  --grid 20 --depth 2 --stress-limit 350 --output /tmp/bracket-3d.json
build/reference-venv/bin/python benchmarks/check_rutsch_separate_volume.py \
  /tmp/bracket-3d.json --output /tmp/bracket-3d-audit.json
build/reference-venv/bin/python benchmarks/rutsch_separate_volume_reference.py \
  --grid 20 --depth 2 --stress-limit 300 --seed /tmp/bracket-3d.json \
  --output /tmp/bracket-3d-warm.json
```

A [feasibility-preserving descent pilot](rutsch_feasible_descent.py)
starts from the 40² KS field and uses a bounded linearized direction
with a nonlinear feasibility line search. It accepts one update and
stops after 24 state evaluations. The
[reassembled field](../docs/assets/data/rutsch-volume-pilot-20261224/feasible-descent-audit40.json)
has volume 0.6622484 and satisfies both sampled limits. The small
improvement indicates that the current line search stalls near the bounds.

## Frozen design padding transfer

The [transfer study](rutsch_padding_transfer.py) prolongs the feasible 40²
raw design to 80² and 160² without optimization. It compares active
normalization with zero exterior padding on the cell-center lattice.
This convention remains an assumption about the source.

| Grid | Active stress KS residual | Padded stress KS residual | Active displacement KS residual | Padded displacement KS residual |
| --- | ---: | ---: | ---: | ---: |
| [80²](../docs/assets/data/rutsch-source-setup-20261224/padding-transfer-80.json) | 1.641 | 1.633 | 0.347 | 0.352 |
| [160²](../docs/assets/data/rutsch-source-setup-20261224/padding-transfer-160.json) | 13.964 | 13.923 | 1.086 | 1.125 |

Both transferred fields fail the sampled constraints. The padded filter
directional checks have relative errors below 3.5e−6. The runs use four
evaluations each, with peak RSS below 245,000 KiB. Refinement changes the
stress sampling and KS aggregation, and the transferred design is frozen.
These values do not establish optimized mesh convergence.

```sh
ulimit -v 4194304
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
build/reference-venv/bin/python benchmarks/rutsch_padding_transfer.py   docs/assets/data/rutsch-separate-volume-20261225/field-warm-40.json   --grid 80 --output /tmp/padding-transfer-80.json
```

## Exact stiffness and source-grid pilot

The source-inspired local augmented-Lagrangian pilot now supports an explicit
zero-exterior filter convention and the 200² source grid. It uses exact
SIMP stiffness (no added stiffness floor), the source's single load, center
stress relaxation, and downward displacement constraints. Zero exterior is
an assumption about padding. The continuation is compressed to 200 updates.

| Grid | Volume | Stress utilization | Displacement utilization |
| --- | ---: | ---: | ---: |
| [80²](../docs/assets/data/rutsch-source-exact-20261225/source-pad-audit-80.json) | 0.28858 | 0.97872 | 1.00118 |
| [200²](../docs/assets/data/rutsch-source-exact-20261225/source-pad-audit-200.json) | 0.27859 | 1.02984 | 1.01868 |
| [200² restored](../docs/assets/data/rutsch-source-exact-20261225/source-restored-audit-200.json) | 0.28867 | 0.96887 | 0.99999 |

The source-grid run took 126.6 seconds and peaked at 349,788 KiB under
the 4 GiB cap. The directional derivative error was 3.0e−7. Both
unrestored constraints exceed the 0.001 utilization tolerance. A separate
19-evaluation segment restoration toward solid recovered feasibility.
It provides a feasible field, with no stationarity or source-volume claim.
The published 0.206 comparison is for stress-only optimization.

```sh
ulimit -v 4194304
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
PY=build/reference-venv/bin/python
timeout 300 $PY benchmarks/rutsch_volume_al_pilot.py --grid 200 \
  --updates 200 --method sdm --stiffness-floor 0 --padding zero_exterior \
  --output /tmp/source-pad-200.json
$PY benchmarks/rutsch_source_restore.py /tmp/source-pad-200.json \
  --output /tmp/source-restored-200.json
$PY benchmarks/check_rutsch_volume_pilot.py /tmp/source-restored-200.json
```

## Exact stiffness with separate loads

The [two-load pilot](rutsch_separate_volume_reference.py) also accepts
exact stiffness and 2D zero-exterior padding. Its vertical stress and
horizontal displacement states remain separate. A 1% solid restoration
made the prior 40² seed feasible under the changed stiffness. The bounded
SLSQP run reached 60 iterations at volume 0.65522. Projected feasible
descent reduced this to 0.64575 in 33 accepted updates and 200 evaluations.
Independent reassembly passes both KS constraints. The projected
stationarity residual is 0.6851, so the result remains unqualified.

[Fields, independent audits and KKT checks](../docs/assets/data/rutsch-separate-exact-20261225/)

```sh
$PY benchmarks/rutsch_exact_stiffness_restore.py \
  docs/assets/data/rutsch-separate-volume-20261225/field-warm-40.json \
  --output /tmp/exact-restored.json
$PY benchmarks/rutsch_separate_volume_reference.py --grid 40 \
  --displacement-limit .00085 --stiffness-floor 0 --padding zero_exterior \
  --seed /tmp/exact-restored.json --output /tmp/exact-optimized.json
$PY benchmarks/rutsch_feasible_direction.py /tmp/exact-optimized.json \
  --output /tmp/exact-direction.json
```

## Source-grid constrained descent

A [bounded projected descent](rutsch_source_feasible.py) starts from the
restored 200² field. It uses the same source load, exact stiffness and
zero-exterior assumption. Conservative KS bounds with parameter 2000
replace the individual constraints during descent. A separate audit checks
the actual sampled maxima.

| Method | Volume | Stress utilization | Displacement utilization |
| --- | ---: | ---: | ---: |
| Segment restoration | 0.288674 | 0.968872 | 0.999989 |
| Projected descent | 0.286019 | 0.999648 | 0.999978 |
| With trial correction | 0.285916 | 0.999925 | 0.999992 |

Both descent runs reach their 100-evaluation limits. They accept 13 and 6
updates respectively. The corrected run has projected stationarity
0.8354 and complementarity 0.00239. Neither run establishes an optimum.
The independent state reassembly agrees within 7.2e−12 relative.
The corrected run uses 420,232 KiB peak RSS and 63.0 seconds.

[Fields and audits](../docs/assets/data/rutsch-source-exact-20261225/)

```sh
$PY benchmarks/rutsch_source_feasible.py /tmp/source-restored-200.json \
  --correction --output /tmp/source-corrected-200.json
$PY benchmarks/check_rutsch_source_kkt.py /tmp/source-corrected-200.json \
  --output /tmp/source-kkt-200.json
```

## Reciprocal approximation screen

The [separable reciprocal screen](rutsch_source_mma.py) starts from the
same restored field and retains the 100-evaluation cap. It uses positive
reciprocal coefficients, two dual constraint multipliers and a feasible
backtracking search. It accepts 13 updates and stops at the evaluation
limit. Volume reaches 0.285295, with stress utilization 0.999692 and
displacement utilization 0.999755. Independent state reassembly agrees
within 2.22e−12 relative. The fitted projected stationarity is 0.8672
and complementarity is 0.7058, both worse than the preceding corrected
descent. The screen does not qualify the optimum.

[Field and audits](../docs/assets/data/rutsch-source-exact-20261225/).

```sh
$PY benchmarks/rutsch_source_mma.py docs/assets/data/rutsch-source-exact-20261225/source-restored-200.json --output /tmp/source-mma-200.json
$PY benchmarks/check_rutsch_volume_pilot.py /tmp/source-mma-200.json
$PY benchmarks/check_rutsch_source_kkt.py /tmp/source-mma-200.json --output /tmp/source-mma-kkt.json
```

## Augmented-Lagrangian screen

The [bounded augmented-Lagrangian screen](rutsch_source_augmented.py)
starts from the same feasible source-grid field. It uses two independent
KS inequalities and a projected inequality multiplier update with
L-BFGS-B subproblems. It retains the best feasible evaluated field within
100 state evaluations. The resulting volume is 0.28845, stress utilization
0.99956 and displacement utilization 0.99987. Independent reassembly
passes within 1.26e−12 relative. The projected stationarity residual
0.8973 and complementarity 0.3869 remain poor. The earlier corrected
descent has lower volume and better stationarity.

[Field and audits](../docs/assets/data/rutsch-source-exact-20261225/)

```sh
$PY benchmarks/rutsch_source_augmented.py docs/assets/data/rutsch-source-exact-20261225/source-restored-200.json --output /tmp/source-augmented.json
$PY benchmarks/check_rutsch_source_kkt.py /tmp/source-augmented.json --output /tmp/source-augmented-kkt.json
$PY benchmarks/check_rutsch_volume_pilot.py /tmp/source-augmented.json
```

## Scaled augmented-Lagrangian screen

The [scaled screen](rutsch_source_scaled_al.py) normalizes the objective by
the initial maximum absolute design derivative and uses larger initial
multipliers and penalties. It retains independent stress and displacement
KS inequalities and the 100-evaluation ceiling. The optimizer stops at its
85-evaluation optimization limit with a feasible field of volume 0.2838834.
Sampled stress and displacement utilizations are 0.999427 and 0.999805.
Independent state reassembly agrees within 2.26e−12 relative. The fitted
projected stationarity is 0.9105 and complementarity is 0.6414. The lower
volume therefore does not qualify the optimization or resolve the padding
assumption. The corrected feasible descent remains better on stationarity.

[Field and audits](../docs/assets/data/rutsch-source-exact-20261225/)

```sh
$PY benchmarks/rutsch_source_scaled_al.py docs/assets/data/rutsch-source-exact-20261225/source-restored-200.json --output /tmp/source-scaled-al.json
$PY benchmarks/check_rutsch_source_kkt.py /tmp/source-scaled-al.json --output /tmp/source-scaled-al-kkt.json
$PY benchmarks/check_rutsch_volume_pilot.py /tmp/source-scaled-al.json
```

## Stress-only source comparison

The [stress-only screen](rutsch_source_stress_only.py) removes the
displacement inequality from the scaled augmented Lagrangian and starts
from the same restored field. It retains the 100-evaluation cap. The
result has volume 0.27972 and stress utilization 0.99996. Displacement
utilization is 1.05628 and is reported for information only. Independent
state reassembly agrees within 7.18e−12 relative. Projected stationarity
is 0.7275, so the result does not qualify the published stress-only
volume of 0.206. The source padding assumption remains unresolved.

[Field and audits](../docs/assets/data/rutsch-source-exact-20261225/)

```sh
$PY benchmarks/rutsch_source_stress_only.py docs/assets/data/rutsch-source-exact-20261225/source-restored-200.json --output /tmp/source-stress-only.json
$PY benchmarks/check_rutsch_source_kkt.py /tmp/source-stress-only.json --output /tmp/source-stress-only-kkt.json
$PY benchmarks/check_rutsch_volume_pilot.py /tmp/source-stress-only.json
```

## Local augmented-Lagrangian screen

The [local screen](rutsch_source_local_al.py) uses individual element stress
and nodal displacement inequalities instead of KS aggregation. It uses
L-BFGS-B subproblems, so the paper's steepest-descent trajectory remains
unmatched. Both screens start from the restored field and cap evaluations
at 100, including a solid-segment feasibility check. The combined run
retains its seed at volume 0.2886745. The stress-only run reaches volume
0.2876576 and stress utilization 0.977315. Neither qualifies an optimum.
Independent state reassembly agrees within 7.16e−12 relative. The
[directional checks](../docs/assets/data/rutsch-source-exact-20261225/source-local-al-derivatives.json)
exercise the local AL at beta 5 on 40² and 200² grids.

[Combined audit](../docs/assets/data/rutsch-source-exact-20261225/source-local-al-audit.json)
· [Stress-only field](../docs/assets/data/rutsch-source-exact-20261225/source-local-stress-al.json)
· [Stress-only audit](../docs/assets/data/rutsch-source-exact-20261225/source-local-stress-al-audit.json)

```sh
$PY benchmarks/check_rutsch_local_al.py --output /tmp/local-al-derivatives.json
$PY benchmarks/rutsch_source_local_al.py docs/assets/data/rutsch-source-exact-20261225/source-restored-200.json --output /tmp/local-al.json
$PY benchmarks/rutsch_source_local_al.py docs/assets/data/rutsch-source-exact-20261225/source-restored-200.json --stress-only --output /tmp/local-stress-al.json
$PY benchmarks/check_rutsch_volume_pilot.py /tmp/local-stress-al.json
```

## Final-subproblem steepest descent

The [SDM screen](rutsch_source_sdm.py) applies the source's normalized
projected gradient, adaptive per-cell move limits and 20-step multiplier
updates to the local AL at fixed beta 5 and maximum penalty. It starts from
the restored field. This isolates the final subproblem and omits the source's
continuation trajectory. The 100-evaluation screen gives volume 0.2882533,
stress utilization 0.932624 and displacement utilization 0.999995.
Independent reassembly agrees within 3.65e−12 relative. Feasibility passes
on the sampled mesh. Stationarity and the published volume remain unqualified.

[Field](../docs/assets/data/rutsch-source-exact-20261225/source-sdm.json)
· [Independent audit](../docs/assets/data/rutsch-source-exact-20261225/source-sdm-audit.json)

```sh
$PY benchmarks/rutsch_source_sdm.py docs/assets/data/rutsch-source-exact-20261225/source-restored-200.json --output /tmp/source-sdm.json
$PY benchmarks/check_rutsch_volume_pilot.py /tmp/source-sdm.json
```

### Continuation from uniform density

The SDM script also implements the source's 20-update subproblems and
geometric beta and penalty schedule, with a final subproblem at stage 49.
The bounded uniform-start screen stops after 91 updates and 100 state
evaluations. It reaches beta 0.13762 and penalty 0.03089, far short of the
final stage. Stress and displacement utilizations are 3.59927 and 3.49360.
Independent reassembly agrees within 4.56e−13 relative and confirms
infeasibility. The screen therefore supplies no final-source comparison.

[Field and history](../docs/assets/data/rutsch-source-exact-20261225/source-sdm-continuation.json)
· [Independent audit](../docs/assets/data/rutsch-source-exact-20261225/source-sdm-continuation-audit.json)

```sh
$PY benchmarks/rutsch_source_sdm.py --continuation --output /tmp/source-sdm-continuation.json
$PY benchmarks/check_rutsch_volume_pilot.py /tmp/source-sdm-continuation.json
```

### Initial density and padding conventions

The [source paper](https://publikationen.bibliothek.kit.edu/1000180149/157899948)
lists uniform initial physical density 1 in Table 3. Its Figure 3 draws
the dashed padding boundary inside the L outline. This supports checking
the interior stress-exclusion strip separately from the filter extension.
The figure alone does not specify the values used outside the domain.

The [initial-density check](../benchmarks/check_rutsch_initial_padding.py)
shows that active-cell normalization preserves uniform density 1 to roundoff.
With zero exterior, the 200² minimum is 0.43651 and the mean is 0.98624
at beta 0.1. This discrepancy makes zero exterior a poor match to the
stated uniform initialization. It does not prove the authors used active
normalization.

A matched active-normalized continuation screen stops at 100 evaluations
and 91 updates, with volume 0.17968, stress utilization 3.39973 and
displacement utilization 3.42403. Independent reassembly agrees within
3.46e−12 relative and confirms infeasibility. The source's final stage
remains beyond the screen budget.

[Initialization evidence](../docs/assets/data/rutsch-source-exact-20261225/source-initial-padding.json)
· [Active field](../docs/assets/data/rutsch-source-exact-20261225/source-sdm-active.json)
· [Independent audit](../docs/assets/data/rutsch-source-exact-20261225/source-sdm-active-audit.json)

```sh
$PY benchmarks/check_rutsch_initial_padding.py --output /tmp/initial-padding.json
$PY benchmarks/rutsch_source_sdm.py --continuation --padding active --output /tmp/active.json
$PY benchmarks/check_rutsch_volume_pilot.py /tmp/active.json
```

## Local feasible descent with active padding

A bounded local linearization screen keeps individual stress and displacement
inequalities and solves a bounded quadratic subproblem with dual polishing.
The active-padding run with second-order correction reaches volume 0.2742924
in 62 state evaluations. Both utilizations are within 1e-8 of one. Independent
assembly agrees within 7.12e-12 relative. The run stops with no feasible
descent found. The projected stationarity estimate is 0.8414, with
complementarity 0.00128 and directional derivative error 7.65e-7.
This does not qualify the published volume or establish the source padding
rule. The 100-evaluation limit remains in force.

[Design and history](../docs/assets/data/rutsch-source-exact-20261225/source-local-active.json)
· [Independent state audit](../docs/assets/data/rutsch-source-exact-20261225/source-local-active-audit.json)
· [Local KKT estimate](../docs/assets/data/rutsch-source-exact-20261225/source-local-active-kkt.json)

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
PY=build/reference-venv/bin/python
$PY benchmarks/rutsch_source_local_descent.py docs/assets/data/rutsch-source-exact-20261225/source-restored-200.json --padding active --correction --output /tmp/local-active.json
$PY benchmarks/check_rutsch_volume_pilot.py /tmp/local-active.json
$PY benchmarks/check_rutsch_local_kkt.py /tmp/local-active.json --output /tmp/local-active-kkt.json
```

## Dual feasibility retry

A bounded dual diagnostic found that the coordinate-polished L-BFGS-B
solution can miss linear feasibility. Retrying the small dual with SLSQP
when the residual exceeds 1e-7 improves the feasible screen. The active
padding run reaches volume 0.271372 at the 100-evaluation cap, with both
utilizations within 1e-8 of one. Independent assembly agrees within 2.80e-12
relative. Projected stationarity is 0.7896 and complementarity is 0.00296.
The derivative check is 7.69e-7. This remains far from qualification.

[Design](../docs/assets/data/rutsch-source-exact-20261225/source-local-slsqp-active.json)
· [State audit](../docs/assets/data/rutsch-source-exact-20261225/source-local-slsqp-audit.json)
· [KKT audit](../docs/assets/data/rutsch-source-exact-20261225/source-local-slsqp-kkt.json)

The preceding coordinate-only result used the implementation at commit
`9cd5f46f`. The current implementation uses the retry with the same command.

## Load and support padding hypothesis

Rutsch et al. cite [Clausen and Andreassen's filter boundary study](https://orbit.dtu.dk/en/publications/on-filter-boundary-conditions-in-topology-optimization/).
Its [author manuscript](https://orbit.dtu.dk/files/140598382/ClausenAndreassen2017_postPrint.pdf)
describes exterior padding with solid near loads and supports and void
elsewhere as a typical choice. This motivates a third convention for
sensitivity testing. It does not establish the values used by Rutsch et al.

The [screen](check_rutsch_boundary_padding.py) assigns exterior lattice
points within one radius of the top support or loaded inner-edge segment
a value of one. Other exterior points have value zero. At 200² the initial
projected density has mean 0.98797 and minimum 0.43651 at beta 0.1.
The derivative check has maximum absolute error 3.33e−11. The result still
does not reproduce a uniformly solid physical initialization. No optimization
qualification follows from this filter-only check.

[200² evidence](../docs/assets/data/rutsch-source-exact-20261225/boundary-padding-200.json)

```sh
ulimit -v 4194304
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for n in 20 40 80 160 200; do
  build/reference-venv/bin/python benchmarks/check_rutsch_boundary_padding.py \
    --grid "$n" --output "/tmp/boundary-padding-$n.json"
done
```

## Published limit combinations

The bounded local solver now accepts the published stress and displacement
limits as explicit inputs. Both constraints are independently reassembled
and their selected derivatives checked. The following runs start from the
same restored design, use active normalization and stop at 100 evaluations.
The 70 / 0.003 row is the earlier dual-retry screen.

| Stress limit | Displacement limit | Volume | Stress utilization | Displacement utilization | Projected stationarity |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 70 | 0.01 | 0.272060 | 0.999776 | 0.306083 | 0.8577 |
| 70 | 0.003 | 0.271372 | 1.000000 | 1.000000 | 0.7896 |
| 500 | 0.003 | 0.272472 | 0.178984 | 1.000000 | 0.8577 |

The state audit gaps for the new cases are below 2.7e−12. None of the
stationarity estimates qualifies an optimum. The runs are warm-started
screens and do not reproduce the source continuation.

[70 / 0.01 state](../docs/assets/data/rutsch-source-exact-20261225/source-70-01-audit.json)
· [70 / 0.01 KKT](../docs/assets/data/rutsch-source-exact-20261225/source-70-01-kkt.json)
· [500 / 0.003 state](../docs/assets/data/rutsch-source-exact-20261225/source-500-003-audit.json)
· [500 / 0.003 KKT](../docs/assets/data/rutsch-source-exact-20261225/source-500-003-kkt.json)

```sh
ulimit -v 4194304
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
PY=build/reference-venv/bin/python
SEED=docs/assets/data/rutsch-source-exact-20261225/source-restored-200.json
$PY benchmarks/rutsch_source_local_descent.py "$SEED" --padding active --correction --stress-limit 70 --displacement-limit .01 --output /tmp/source-70-01.json
$PY benchmarks/rutsch_source_local_descent.py "$SEED" --padding active --correction --stress-limit 500 --displacement-limit .003 --output /tmp/source-500-003.json
$PY benchmarks/check_rutsch_volume_pilot.py /tmp/source-70-01.json
$PY benchmarks/check_rutsch_local_kkt.py /tmp/source-70-01.json --output /tmp/kkt.json
```

The load/support-aware padding hypothesis also runs through the full
local screen at 70 / 0.003. It reaches volume 0.277028, stress utilization
0.999914 and displacement utilization 0.999999 in 100 evaluations.
The independent state gap is 7.00e−12 and stationarity is 0.8189.
This does not establish the source's padding rule.

[Design](../docs/assets/data/rutsch-source-exact-20261225/source-boundary-local.json)
· [State](../docs/assets/data/rutsch-source-exact-20261225/source-boundary-audit.json)
· [KKT](../docs/assets/data/rutsch-source-exact-20261225/source-boundary-kkt.json)

## Trust-region and scaled local AL screens

A trust-region quadratic variant adapts the move bound and inverse curvature
using accepted steps. It retains the full feasibility checks and the
100-evaluation limit. Starting from the restored active-normalization field,
it reaches volume 0.27865, stress utilization 1.00000 and displacement
utilization 0.99483. The independent state gap is 5.21e−12. Its projected
stationarity estimate is 0.8710, and the earlier local screen remains better
at volume 0.27137 and stationarity 0.7896.

A scaled local augmented-Lagrangian screen uses every local inequality and
separate multipliers. Within 100 evaluations its best feasible field is
the original seed, at volume 0.29266. The first two completed subproblems
have maximum violations 0.3125 and 0.04525. The independent audit confirms
the retained seed and its stationarity estimate 0.8041. This screen provides
no source optimum or continuation qualification.

[Trust design](../docs/assets/data/rutsch-source-exact-20261225/source-trust-active.json)
· [Trust audit](../docs/assets/data/rutsch-source-exact-20261225/source-trust-active-audit.json)
· [Trust KKT](../docs/assets/data/rutsch-source-exact-20261225/source-trust-active-kkt.json)
· [Scaled AL summary](../docs/assets/data/rutsch-source-exact-20261225/source-scaled-local-summary.json)
· [Scaled AL audit](../docs/assets/data/rutsch-source-exact-20261225/source-scaled-local-audit.json)
· [Scaled AL KKT](../docs/assets/data/rutsch-source-exact-20261225/source-scaled-local-kkt.json)

```sh
ulimit -v 4194304
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
PY=build/reference-venv/bin/python
SEED=docs/assets/data/rutsch-source-exact-20261225/source-restored-200.json
$PY benchmarks/rutsch_source_local_descent.py "$SEED" --padding active --correction --trust-region --output /tmp/trust.json
$PY benchmarks/rutsch_source_scaled_local_al.py "$SEED" --output /tmp/scaled-local.json
$PY benchmarks/check_rutsch_volume_pilot.py /tmp/trust.json
$PY benchmarks/check_rutsch_local_kkt.py /tmp/trust.json --output /tmp/trust-kkt.json
```

## Source projection and continuation screen

The [bounded source-schedule screen](rutsch_source_projection_sdm.py)
uses the inverse projection for the design lower bound in Appendix A.10.
The physical projection has no added density offset. Active-normalized
filtering preserves constant fields and the physical floor. The screen
uses the published 20 steps per subproblem and the continuation rate
toward 1,000 iterations, with four subproblems and 84 evaluations including
the four multiplier updates. The assumed padding convention remains open.

At 200² the final screened volume is 0.18585, with stress utilization 4.1494
and displacement utilization 3.6538. Both limits fail. The screen stops
before the final continuation parameters and cannot qualify the source
result. The new projection derivative passes directional checks at 20²
and 200² with maximum relative errors 9.25e−7 and 1.07e−6.

[Screen history](../docs/assets/data/rutsch-source-exact-20261225/source-projection-sdm.json)
· [Derivative checks](../docs/assets/data/rutsch-source-exact-20261225/source-projection-derivative.json)

```sh
ulimit -v 4194304
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
build/reference-venv/bin/python benchmarks/rutsch_source_projection_sdm.py \
  --grid 200 --output /tmp/source-projection-sdm.json
```

## Conservative KS augmented-Lagrangian screen

The [alternative screen](rutsch_source_ks_al.py) uses two conservative
log-sum-exp constraints with parameter 2000 and separate adjoints. Every
evaluation also checks the original local inequalities. It starts from the
restored field, uses the active-normalized filter and source inverse
projection at beta 5, and reserves the last 20 of 100 evaluations for
feasible segment restoration. This fixed-projection screen does not
reproduce the source continuation or establish the source padding rule.

The best checked feasible field has volume 0.282338, stress utilization
0.999427 and displacement utilization 0.979290. Independent reassembly
agrees within 2.07e−12 and the state residual is 2.17e−11. The projected
stationarity estimate is 0.7644. The earlier local screen reaches volume
0.271372, so this screen does not improve the best feasible volume or
qualify stationarity. The KS derivative check has relative error 6.37e−8.

[Design](../docs/assets/data/rutsch-ks-al-20261225/design.json)
· [State audit](../docs/assets/data/rutsch-ks-al-20261225/state-audit.json)
· [KKT audit](../docs/assets/data/rutsch-ks-al-20261225/kkt.json)

```sh
ulimit -v 4194304
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
PY=build/reference-venv/bin/python
$PY benchmarks/rutsch_source_ks_al.py --check-gradient
$PY benchmarks/rutsch_source_ks_al.py docs/assets/data/rutsch-source-exact-20261225/source-restored-200.json --output /tmp/ks-al.json
$PY benchmarks/check_rutsch_volume_pilot.py /tmp/ks-al.json
$PY benchmarks/check_rutsch_local_kkt.py /tmp/ks-al.json --output /tmp/ks-kkt.json
```

## Uncapped source-projection descent

The [feasible descent](rutsch_source_local_descent.py) accepts the source inverse
projection and its density bound. Every trial is checked against the original
local inequalities. An inexact scaled dual proposal is permitted up to 1e−5
linear residual, with nonlinear feasibility and descent still required. Dual
polishing follows the bound-constrained optimizers and is limited to five
coordinate sweeps. These are numerical subproblem controls. The qualification
run has no evaluation cap.

The [checkpoint design](../docs/assets/data/qualification-20261229/source-design.json)
uses active-normalized filtering, an assumed padding convention. Its independently
reassembled volume is 0.26238848. Stress and displacement utilizations are
0.99999994 and 0.99999998. The [state audit](../docs/assets/data/qualification-20261229/source-state-audit.json)
reports a maximum relative gap of 1.65e−11. The [KKT audit](../docs/assets/data/qualification-20261229/source-kkt.json)
estimates projected stationarity 0.5741 and complementarity 0.1170.
The field remains unqualified. The source padding rule is still unverified.

```sh
ulimit -v 4194304
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
PY=build/reference-venv/bin/python
$PY benchmarks/rutsch_source_local_descent.py \
  docs/assets/data/qualification-20261229/source-design.json --padding active \
  --source-inverse --correction --checkpoint-file build/source-checkpoint.json \
  --output build/source-final.json
$PY benchmarks/check_rutsch_volume_pilot.py build/source-final.json
$PY benchmarks/check_rutsch_local_kkt.py build/source-final.json --output build/source-kkt.json
```

The extended-residual local augmented-Lagrangian refinement also accepts the
source inverse projection. Starting from the checkpoint above, it reaches
volume 0.26205256 and stops on numerical stagnation after 17 outer steps.
The independently reassembled stress and displacement utilizations are
0.9999734 and 0.9979997. The [state audit](../docs/assets/data/qualification-20261229/source-al-state-audit.json)
and [KKT audit](../docs/assets/data/qualification-20261229/source-al-kkt.json)
check the [design](../docs/assets/data/qualification-20261229/source-al-design.json).
Projected stationarity is 0.8704, so the improved feasible volume does not
qualify the optimum. The assumed padding remains unresolved.

The preceding feasible descent was interrupted after successive volume
reductions fell below 1e−12. The implementation now detects that numerical
stagnation automatically. The refined multiplier audit uses a bound-constrained
least-squares merit fit and records its optimizer status.
