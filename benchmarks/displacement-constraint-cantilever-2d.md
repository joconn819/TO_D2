# 2D elasticity displacement constraint

This is the first mechanical response inequality in the case runner. The
Q1 16×8 cantilever uses NAND, a compliance objective, MMA, and the existing
density-weighted two-field filter. The extra inequality limits the downward
displacement projection at normalized point `(0.8, 0.5)` to 60, scaled by 60.
The load remains the centered 20% patch on the right face.

| Backend | Initial compliance | Final compliance | Initial projection | Final projection | Bound |
| --- | ---: | ---: | ---: | ---: | ---: |
| CPU Serial | 33.174502600120249 | 13.050370281488718 | 94.289048329154241 | 37.426112535797351 | 60 |
| CUDA design kernels | 33.174502600120249 | 13.050370281488718 | 94.289048329149740 | 37.426112535800875 | 60 |

Both runs completed 12 updates and meet the response bound. Objective, volume,
displacement response, and normalized constraint residual are recorded in the
optimization history and summary. The linear-solve trace labels each
displacement adjoint solve. A directional finite-difference check of the
filtered adjoint gradient passes on Serial and CUDA. The objective and
constraint histories match within the existing backend parity tolerance.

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
