# Point displacement magnitude constraint

A generated 2D cantilever can constrain the Euclidean norm of displacement
at a normalized point. MMA uses the gradient of the norm, obtained from the
unit displacement direction and an adjoint solve. At zero displacement the
implementation selects the zero subgradient. One load and one displacement
constraint are supported with assembled or portable Q1 operators and
two-field density filtering.

The 16×8 fixture evaluates an off-axis point with both displacement components
nonzero. Independent Q1 assembly matches the initial and final magnitudes
within 2.9e−8 relative, including VTU rounding. The final magnitude is
29.8139 against a bound of 60. Native directional finite differences pass
within 8e−9 on Serial and CUDA, including a zero-displacement clamp check.
The twelve-update run is iteration-limited and remains gray.

Run `python3 tools/topd2.py run cases/elasticity-displacement-magnitude-2d.json --executable build/repo-serial/projection-bin/topd2 --output-dir /tmp/displacement-magnitude --no-realization`.
Check with `OPENBLAS_NUM_THREADS=1 build/reference-venv/bin/python benchmarks/check_displacement_magnitude.py cases/elasticity-displacement-magnitude-2d.json /tmp/displacement-magnitude`.
The native gradient test is `test_elasticity_stress_gradient`.

[Evidence](../docs/assets/data/displacement-magnitude-20261221/).
