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
