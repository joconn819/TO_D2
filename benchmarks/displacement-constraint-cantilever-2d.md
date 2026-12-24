# 2D elasticity displacement constraint

This is the first mechanical response inequality in the case runner. The
Q1 16×8 cantilever uses NAND, a compliance objective, MMA, and the existing
density-weighted two-field filter. The extra inequality limits the downward
displacement projection at normalized point `(0.8, 0.5)` to 60, scaled by 60.
The right-face load is integrated over the exact centered 20% patch (resultant
vertical force −0.2), including partial boundary cells.

| Backend | Initial compliance | Final compliance | Initial projection | Final projection | Bound |
| --- | ---: | ---: | ---: | ---: | ---: |
| CPU Serial | 21.271594823616680 | 8.282073739139602 | 75.425344984061310 | 29.661890547992270 | 60 |
| CUDA design kernels | 21.271594823617310 | 8.282073739139806 | 75.425344984063570 | 29.661890547988750 | 60 |

Both runs completed 12 updates and meet the response bound. Objective, volume,
displacement response, and normalized constraint residual are recorded in the
optimization history and summary. The linear-solve trace labels each
displacement adjoint solve. A directional finite-difference check of the
filtered adjoint gradient passes on Serial and CUDA. The objective and
constraint histories match within the existing backend parity tolerance.

The CPU and CUDA histories contain 13 rows (initial field plus 12 updates) and
match within the existing backend parity tolerance. The independent Q1
plane-strain solve matches the application initial compliance and projection
within `2.0e−13` relative; final Float32 VTU density responses agree within
`2.9e−8`. The prior whole-row rule loaded 25% of the 8-row boundary and is
superseded; its inputs and outputs remain archived in the
[`25% load record`](../docs/assets/data/displacement-constraint-independent-reference-pre-fix-25pct/).
See the [updated independent reference](displacement-constraint-reference.md)
and [run archive](../docs/assets/data/displacement-constraint-independent-reference/).

The case is an implementation and derivative check, not a literature
reproduction or convergence study. A tighter bound of 50 caused the current
constrained-MMA dual to fail its feasibility/complementarity gate, while 60
completed; robust recovery across tighter or infeasible starting points is
still open. The current mechanical constraint is limited to one load, 2D
NAND cantilever compliance, assembled operators, Q1/Q2, MMA, and two-field
density filtering. It rejects projection, regularization, passive regions,
one-field mapping, and checkpointing. The heat mean-temperature constraint
path remains independent. See the runnable
[`case file`](../cases/elasticity-displacement-constraint-2d.json).

## Refined response and tighter bound

The 32×16 case uses the same physical patch, point, filter radius and bound 60.
With move limit 0.05 it reaches the 0.01 change tolerance at update 104.
The final compliance is 7.46539 and displacement projection is 26.63683.
Independent exact-patch Q1 responses agree within 1.08e−8 relative; the
largest free residual and force imbalance are 4.36e−14 and 3.40e−13.
The final constraint is inactive.

A separately specified bound of 40 failed with
`constrained MMA inequality is infeasible within move bounds`. This does
not establish an active constrained optimum. The [archive](../docs/assets/data/displacement-refined-20261216/)
contains the successful run and the failure record. Reproduce the independent
comparison with `benchmarks/check_displacement_constraint.py`, passing the
case, final VTU and optimization JSON.

## Active displacement bound through staged warm starts

The 32×16 cantilever now supports a fresh MMA run from its saved raw
structured design. Each stage resets the MMA asymptotes. The two-inequality
dual solver nests the volume-multiplier search inside the response-multiplier
search to handle strongly coupled gradients. It still rejects infeasible
move-bound subproblems.

Starting from the bound-60 design, stage 1 uses bound 26, move 0.2 and
300 updates. Stage 2 uses move 0.05 and at most 300 updates. Both use the
same response scale of 60. The final stage starts from the frozen Serial
stage-2 design, uses move 0.005 and runs for 300 updates.

| Stage | Serial projection | CUDA projection | Interpretation |
|---|---:|---:|---|
| 1 | 26.070687 | 26.020705 | Both exceed 26; continuation only |
| 2 | 26.000000 | 26.001547 | Serial reaches change tolerance, CUDA remains above bound |
| 3 | 26.0000014 | 25.999999997 | Both within the independent 2e−6 relative feasibility gate |

Stage 3 compliance is 7.44452661 on Serial and 7.44452638 on CUDA.
Independent Q1 response errors are below 1.2e−8 relative. The maximum
scaled history gap is 6.14e−7 for displacement and the largest true
linear residual is 2.60e−13. Both final runs reach the 300-update cap.
The bound is active to numerical tolerance, while stationarity and
mesh independence remain unqualified.

A stage-3 move of 0.01 gave a history displacement gap of 2.049e−6,
just above the 2e−6 parity gate. The smaller move was then tested
with the same frozen starting field. Stages 1 and 2 do not pass
history parity and are retained as continuation diagnostics. Earlier
direct tight-bound starts also failed move-bound feasibility.

The [archive](../docs/assets/data/displacement-active-20261224/)
contains stage fields, histories, independent checks and frozen inputs.
Use the three `cases/displacement-active-stage{1,2,3}.json` cases
with `tools/topd2.py run` and the current
`BUILD/projection-bin/topd2` executable. The cases reference the
archived starting designs. Check stage 3 with:

```sh
python3 benchmarks/check_displacement_constraint.py \
  cases/displacement-active-stage3.json OUT/displacement-active-stage3.vtu \
  OUT/displacement-active-stage3.optimization.json
```

The intermediate stages can be audited with `--allow-infeasible`.

## 64×32 active-bound refinement

The 32×16 Serial raw design was transferred to 64×32 by bilinear
interpolation at cell centers, with nearest extension at the boundary.
The transfer preserves physical geometry and is independently reproducible.
The transferred field initially gives compliance 7.65123 and displacement
26.54522. A 0.2-move stage restores the bound, followed by matched
Serial/CUDA runs with move 0.005 and a 300-update cap.

| Mesh | Serial compliance | Serial displacement | Stop |
|---|---:|---:|---|
| 32×16 | 7.44452661 | 26.0000014 | 300-update cap |
| 64×32 | 7.48910994 | 25.9999999993 | 300-update cap |

The compliance rises by 0.599% across these separately optimized fields.
The CUDA 64×32 result agrees with Serial to within 8.33e−11 scaled
displacement history error. Independent Q1 checks pass. Both meshes
meet the active bound within the reference tolerance. Two meshes and
capped updates leave stationarity and mesh independence open.

The [archive](../docs/assets/data/displacement-active-20261224/mesh64/)
contains the stages and checks. Reproduce the transfer with:

```sh
d=docs/assets/data/displacement-active-20261224
python3 benchmarks/transfer_displacement_design.py \
  cases/displacement-active-stage3.json \
  "$d/stage3-serial/displacement-active-stage3.design.json" \
  cases/displacement-active-64x32.json /tmp/transferred.json
cmp "$d/inputs/transferred-64x32.design.json" /tmp/transferred.json
```

The 64×32 stage-1 case starts from the transferred field. The final case
uses the archived Serial stage-1 design for both backends.

## Realized displacement and volume

An independent plane-strain Q1 screen thresholds the saved 32×16 and 64×32
Serial physical fields. It restores the clamp, load patch cells and cells
touching the displacement evaluation point, removes unanchored islands, and
checks the planar boundary before solving. The point must belong to the
connected load-bearing component. These attachment additions count toward
the reported volume.

| Grid | Threshold | Solid volume | Displacement | Result |
|---|---:|---:|---:|---|
| 32×16 | 0.2 | 0.7461 | 6.384 | Over volume |
| 32×16 | 0.3 | 0.6719 | 7.088 | Over volume |
| 32×16 | 0.4 | 0.5625 | 13.769 | Over volume |
| 64×32 | 0.2 | 0.7461 | 6.207 | Over volume |
| 64×32 | 0.3 | 0.6660 | 7.116 | Over volume |
| 64×32 | 0.4 | 0.5542 | 13.464 | Over volume |

At 0.5 the response point disconnects on both meshes. At 0.6 the
attachments disconnect. All accepted solves satisfy the displacement bound
of 26 and equilibrium gates of 1e−8. None meets the 0.4 solid volume
target. The [results](../docs/assets/data/displacement-solid-20261224/thresholds.json)
record density hashes and all rejection reasons.

An exhaustive inclusive-threshold search then checks every connected
candidate within the volume budget. Connectivity is monotone as the
threshold rises, so a binary search finds the final connected level first.
The minimum connected volumes are 0.38477 and 0.38525, respectively,
before checking manifoldness. The corresponding masks have point contacts.
There are 8 and 38 in-budget connected levels, of which 7 and 37 pass
the planar profile check. None satisfies the displacement bound. The
smallest displacement among valid masks is 49.85 on 32×16 and 44.72 on
64×32. This rules out a uniform inclusive threshold under the stated
attachment and island rules for these saved fields. Edited geometries
remain outside the search.

```sh
ulimit -v 4194304
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 benchmarks/check_displacement_solid.py --output /tmp/thresholds.json
python3 tests/test_displacement_solid.py
```
