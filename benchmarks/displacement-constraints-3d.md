# 3D point-displacement constraints

A generated 2×1×1 cantilever can constrain point displacement magnitude or
its projection onto a normalized direction while minimizing compliance.
Declare a normalized `{x,y,z}` point, a positive displacement scale and an
upper bound in displacement units. Projection also takes three direction
components. The normalized residual is `(response - upper_bound) / scale`.

The implementation uses a state and point-load adjoint, the density-filter
transpose and a two-inequality MMA update for volume and displacement.
It supports fixed-SIMP NAND MMA with assembled or
portable operators, density filtering, and no region roles, density projection,
regularization or warm start.

The [named-load example](named-displacement-3d.md) selects a compliance
objective and a displacement constraint from separate vertical-traction states.
The named path supports one displacement constraint.

Eight-update 8×4×4 pilots on Serial and CUDA reduce compliance and finish
within the displacement and volume bounds. Independent Q1 reanalysis checks
both response values and compliance. The 3D objective gradient test also
checks the shared point adjoint against finite differences.

Tighter exploratory bounds failed when the constrained MMA subproblem could
not satisfy its move bounds or dual feasibility and complementarity gates.
These pilots establish wiring and feasible endpoints for the supplied cases.
They do not establish general feasibility restoration or convergence.

```bash
build/reference-venv/bin/python benchmarks/check_displacement_constraints_3d.py \
  --backend serial --executable build/repo-serial/projection-bin/topd2 \
  --output /tmp/displacement-constraints-serial
build/reference-venv/bin/python benchmarks/check_displacement_constraints_3d.py \
  --backend cuda --executable build/repo-cuda/projection-bin/topd2 \
  --output /tmp/displacement-constraints-cuda
```
