# Projected displacement objective

A generated 2D Q1 cantilever can minimize a signed point displacement
projection with MMA and the existing volume bound. The point uses normalized
mesh coordinates. The supplied direction is normalized to unit length.
The objective is the signed projection divided by the positive scale.
The direction matters. Reversing it changes the optimization problem and can
favor a very flexible design under a volume upper bound.

This slice uses one load, assembled operators and two-field density filtering.
Response constraints, regional roles, projection, regularization and restart
are unsupported. The summary records the raw response and scale, and the
history labels the optimized value as objective.

On the 16×8 fixture the normalized objective changes from 1.25709 to
0.353114 in five updates. Independent Q1 responses agree within 1e−8
relative on Serial and CUDA. The existing displacement-constraint adjoint
supplies the gradient. The run is iteration-limited and does not establish
convergence. A separate two-update reversed-direction control confirms signed
behavior and reduces the volume to 0.152.

Run `python3 tools/topd2.py run cases/elasticity-displacement-objective-2d.json --executable build/repo-serial/projection-bin/topd2 --output-dir /tmp/displacement-objective --no-realization`.
Check with `OPENBLAS_NUM_THREADS=1 build/reference-venv/bin/python benchmarks/check_displacement_objective.py cases/elasticity-displacement-objective-2d.json /tmp/displacement-objective`.
[Backend evidence](../docs/assets/data/displacement-objective-20261221/)
