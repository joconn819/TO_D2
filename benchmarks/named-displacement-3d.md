# Named displacement constraint on a 3D cantilever

The [case](../cases/elasticity-named-displacement-constraint-3d.json)
minimizes the compliance of `bending` and bounds displacement magnitude
under `offset`. Each load has its own clipped vertical traction patch and
state solve. The shared design receives the compliance gradient from the
selected objective and the displacement adjoint gradient from the selected
constraint. No load weights are needed for this named selection.

This path supports generated 3D boxes, MMA, fixed SIMP and two-field
density filtering. It currently accepts one displacement constraint.
The original example uses vertical end-face tractions. The
[compression/transverse example](compression-transverse-3d.md) also supports
Cartesian traction vectors. 3D stress constraints and L-bracket geometry
remain outside this path.

## Verification

On the 8×4×4 grid, eight updates reduce the selected compliance from
8.04379 to 2.95092. The offset displacement changes from 46.2873 to
16.5154 against a bound of 44. The final constraint is inactive and the
run stops at its fixed update budget.

A separate first-update control uses a tighter bound of 31.5. Changing
only the constraint load changes the physical density by up to 0.03811.
Changing only the objective load changes it by 0.03049. Relaxing the
bound changes it by 0.01880. Reordering the loads or changing their
compatibility weights leaves the exported field unchanged. The tight
first update has a positive nonlinear constraint residual of 0.06393.
MMA enforces its local approximation, so this update does not establish
nonlinear feasibility. A bound of 30 was infeasible within the move
limits in the tested first step.

Independent Q1 assembly checks both load compliances and the selected
displacement at the initial and final fields. Relative response errors
are below 1.8e−8. Serial and CUDA exported density fields agree at
Float32 precision. The study does not establish stationarity or mesh
convergence.

[Serial evidence](../docs/assets/data/named-displacement-3d-20261224/serial/)
· [CUDA evidence](../docs/assets/data/named-displacement-3d-20261224/cuda/)

```sh
ulimit -v 4194304
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 DEAL_II_NUM_THREADS=1
build/reference-venv/bin/python benchmarks/check_named_displacement_3d.py \
  /tmp/named-displacement-serial --run serial
```
